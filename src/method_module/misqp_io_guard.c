/*
 * misqp_io_guard.c -- MISQP's own diagnostics must not end the run.
 *
 * lib/misqp/gnu/libmisqp.so is prebuilt, with no source in the tree: GCC 4.4.7
 * compiled it, and the run links libgfortran 10. The I/O parameter blocks the
 * library hands _gfortran_st_write and its siblings are a private ABI between a
 * compiler and its own libgfortran, and it changed between the two, so every
 * Fortran I/O statement inside the library is decoded from the wrong offsets
 * and ends the process with a libgfortran runtime error, exit code 2
 * (internal note 2026-09-12-misqp, section 1). RUN_MISQP passes iprint = 0,
 * which keeps misqp.f quiet, but the diagnostics of its QP solver QL are not
 * under it. On NIST StRD hahn1 (both official start points) and kirby2 (start1)
 * one misqp local search ended the whole run with
 *
 *     At line 240 of file ql.f (unit = 61, file = 'fort.61')
 *     Fortran runtime error: Missing initial left parenthesis in format
 *
 * (S3, 2026-10-21; the format is the library's own, "(/8X,'*** ERROR (QL): ...')",
 * and is fine: the decode is not). There is no source to rebuild, so the
 * library's calls to the libgfortran I/O entry points are pointed at no-ops: its
 * own GOT slots for the eight I/O symbols it imports -- and nobody else's -- are
 * rewritten once, before the first MISQP call. The run's own Fortran I/O does not
 * go through the library's GOT and is untouched, and so is every other
 * libgfortran routine the library calls (string helpers, integer powers,
 * runtime_error). A dropped statement leaves the library on the path it takes
 * after printing: QL returns its failure code and MISQP its IFAIL, and RUN_MISQP
 * ends the search with the best point it had (it always returns that one).
 *
 * The only thing lost is the message, which never got printed anyway. The count
 * of dropped statements is kept, and misqpioreport_ says once per process that
 * there were some.
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE        /* dl_iterate_phdr */
#endif
#include <link.h>
#include <elf.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>

#include "misqp_io_guard.h"

static long          s_dropped   = 0;    /* I/O statements of the library that were dropped */
static int           s_slots     = -1;   /* GOT slots rewritten; -1 until the guard ran     */
static int           s_warned    = 0;
static pthread_once_t s_once     = PTHREAD_ONCE_INIT;

/* What the eight entry points become. A statement starts with st_open or st_write
   (counted) and is fed by transfer_* and closed by st_write_done or st_close
   (ignored); nothing they are handed is read -- it is laid out for another ABI. */
static void dropped_statement(void *p)                  { (void) p; __atomic_add_fetch(&s_dropped, 1, __ATOMIC_RELAXED); }
static void dropped_close(void *p)                      { (void) p; }
static void dropped_transfer(void *dt, void *p, int k)  { (void) dt; (void) p; (void) k; }

static const struct { const char *name; void *to; } k_io[] = {
    { "_gfortran_st_open",            (void *) dropped_statement },
    { "_gfortran_st_write",           (void *) dropped_statement },
    { "_gfortran_st_close",           (void *) dropped_close     },
    { "_gfortran_st_write_done",      (void *) dropped_close     },
    { "_gfortran_transfer_integer",   (void *) dropped_transfer  },
    { "_gfortran_transfer_real",      (void *) dropped_transfer  },
    { "_gfortran_transfer_character", (void *) dropped_transfer  },
    { "_gfortran_transfer_logical",   (void *) dropped_transfer  },
    { NULL, NULL }
};

#if defined(__x86_64__)
/* One loaded object: if it is the MISQP library, rewrite the PLT slots of the
   eight symbols. The library is lazily bound and has no RELRO segment, so its
   GOT is writable; mprotect makes sure of it without assuming it. */
static int patch_object(struct dl_phdr_info *info, size_t size, void *data)
{
    int *slots = (int *) data;
    const ElfW(Dyn) *d = NULL;
    const ElfW(Sym) *symtab = NULL;
    const char *strtab = NULL;
    const ElfW(Rela) *jmprel = NULL;
    size_t pltrelsz = 0, i;
    long pagesz = sysconf(_SC_PAGESIZE);
    int k;
    (void) size;

    if (info->dlpi_name == NULL || strstr(info->dlpi_name, "libmisqp") == NULL) return 0;
    for (k = 0; k < info->dlpi_phnum; k++)
        if (info->dlpi_phdr[k].p_type == PT_DYNAMIC)
            d = (const ElfW(Dyn) *) (info->dlpi_addr + info->dlpi_phdr[k].p_vaddr);
    if (d == NULL || pagesz <= 0) return 1;
    for (; d->d_tag != DT_NULL; d++) {
        ElfW(Addr) v = d->d_un.d_ptr;
        /* glibc relocates these entries of a shared object's dynamic section in
           place; one that is still an offset is smaller than the load address */
        if ((d->d_tag == DT_SYMTAB || d->d_tag == DT_STRTAB || d->d_tag == DT_JMPREL) && v < info->dlpi_addr)
            v += info->dlpi_addr;
        if (d->d_tag == DT_SYMTAB)        symtab = (const ElfW(Sym) *) v;
        else if (d->d_tag == DT_STRTAB)   strtab = (const char *) v;
        else if (d->d_tag == DT_JMPREL)   jmprel = (const ElfW(Rela) *) v;
        else if (d->d_tag == DT_PLTRELSZ) pltrelsz = (size_t) d->d_un.d_val;
    }
    if (symtab == NULL || strtab == NULL || jmprel == NULL) return 1;
    for (i = 0; i < pltrelsz / sizeof(ElfW(Rela)); i++) {
        const ElfW(Rela) *r = &jmprel[i];
        const char *name;
        if (ELF64_R_TYPE(r->r_info) != R_X86_64_JUMP_SLOT) continue;
        name = strtab + symtab[ELF64_R_SYM(r->r_info)].st_name;
        for (k = 0; k_io[k].name != NULL; k++) {
            if (strcmp(name, k_io[k].name) == 0) {
                void **slot = (void **) (info->dlpi_addr + r->r_offset);
                uintptr_t page = (uintptr_t) slot & ~((uintptr_t) pagesz - 1);
                if (mprotect((void *) page, (size_t) pagesz, PROT_READ | PROT_WRITE) == 0) {
                    *slot = k_io[k].to;
                    (*slots)++;
                }
                break;
            }
        }
    }
    return 1;
}
#endif

static void install(void)
{
    int slots = 0;
#if defined(__x86_64__)
    dl_iterate_phdr(patch_object, &slots);
#endif
    s_slots = slots;
}

void misqpioguard_(void)
{
    pthread_once(&s_once, install);
}

int misqp_io_guard_slots(void)
{
    return s_slots;
}

long misqp_io_dropped(void)
{
    return __atomic_load_n(&s_dropped, __ATOMIC_RELAXED);
}

void misqpioreport_(void)
{
    if (s_warned || misqp_io_dropped() == 0) return;
    s_warned = 1;
    fprintf(stderr, "WARNING: misqp: the MISQP library tried to print a diagnostic of its own (its QP solver's, "
            "e.g. an internal error of the subproblem). Its Fortran I/O cannot run with this libgfortran "
            "(internal note 2026-09-12-misqp) and would end the run, so the statement was dropped: the "
            "local search ends on the library's failure code with the best point it had. Said once per "
            "process.\n");
    fflush(stderr);
}
