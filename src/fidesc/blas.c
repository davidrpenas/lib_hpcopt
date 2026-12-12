/* fidesc OpenBLAS layer (P1a Task 3).
 *
 * - The two OpenBLAS builds that numpy and scipy load are dlopened RTLD_NOW | RTLD_LOCAL
 *   | RTLD_DEEPBIND by absolute path and never linked (design spec §3; H1): npl is
 *   numpy's ILP64 build (int64_t integers, symbols scipy_cblas_<x>64_), spl is scipy's
 *   LP64 build (int32_t, symbols scipy_<x>_).
 *   RTLD_LOCAL keeps the unprefixed LAPACK symbols of each build from binding to the
 *   other and keeps both builds out of the global scope. It does not keep the global
 *   scope out of the builds: each one resolves there first the names it both defines and
 *   references through a dynamic relocation (4,796 over the two builds, 893 of them
 *   without the scipy_ prefix). fidesc's calls of P1a and P1b execute six of the
 *   unprefixed ones (the routines added since, npl dgeev, spl dgelsd and dgelsy in P1c and
 *   npl dsyevd in P1d, are not counted): dlarf1f_ and dlarft_lvl2_ (npl, dgelsd);
 *   droundup_lwork_, dnrm2_k_SKYLAKEX, dcopy_k_SKYLAKEX and dswap_k_SKYLAKEX (spl, dgesdd,
 *   dsyevr, dnrm2). A host that
 *   defines one of them (its executable, a DT_NEEDED library, LD_PRELOAD, an RTLD_GLOBAL
 *   dlopen made before fx_blas_init) would run in place of the build's own code while
 *   every status stays FIDES_OK. Likewise the builds' imports from their bundled
 *   libgfortran (_gfortran_concat_string, which dgesdd, dgelsd and dsyevr execute,
 *   _gfortran_etime, and in npl _gfortran_pow_r8_i8, which dgelsd may execute once
 *   min(m, n) > 25, and _gfortran_pow_r4_i8, which only single-precision and complex
 *   routines call) would bind to a Fortran host's libgfortran.
 *   RTLD_DEEPBIND (fx_deepbind) puts each build's own scope (the build and what it
 *   needs: its bundled libgfortran and libquadmath, and the process's libm, libpthread,
 *   libc, libz, libgcc_s and ld.so) ahead of the global one and closes both. It leaves
 *   open:
 *   - a process whose allocator is not libc's, or cannot be shown to be, or that has a
 *     sanitizer runtime that intercepts dlopen (ASan, TSan): the flag is dropped there
 *     (fx_deepbind) and the builds bind as before;
 *   - omp_in_parallel, which neither build nor its libraries define (a host's libgomp
 *     answers it);
 *   - libm, libc and the other system libraries of that scope, which are the host's
 *     either way (design spec §11). With the flag the builds bind those libraries' own
 *     definitions ahead of a host's: a memset or memcpy that the executable defines
 *     (build/test_limits) or a profiler's wrapper does not see their calls, and they
 *     print to libc's stderr and stdout, not to an executable's COPY-relocated copies.
 *     A conforming memset or memcpy writes the same bytes, and the streams carry
 *     diagnostics only, so no result depends on it;
 *   - a build the process had already loaded when fx_blas_init ran: it keeps the
 *     bindings of that first load (in a Python process: numpy's and scipy's own
 *     instances).
 * - numpy's ndarray.dot is emulated for the operands fides uses
 *   (numpy/_core/src/common/cblasfuncs.c cblas_matrixproduct; DOUBLE_dot of
 *   numpy/_core/src/multiarray/arraytypes.c.src; p0-facts "Probe suite" item 4 and the
 *   dgemv probes). Each function names the shape-class branch it reproduces.
 * - numpy.linalg.norm is sqrt(0.0 + ddot) unscaled; scipy.linalg.norm is spl dnrm2 (H4).
 *
 * Hazards handled in this file (Appendix T §8.1, p0-facts):
 * - H1: the routine, the library and the integer width of every call are those numpy
 *   and scipy use; OPENBLAS_NUM_THREADS=1 comes from env.sh.
 * - H2: the layout decides the dgemv kernel (RowMajor/NoTrans and ColMajor/NoTrans run
 *   different kernels); fx_np_matvec takes the layout explicitly.
 * - H4: the two norms are never mixed: fx_np_norm overflows above ~1.34e154, fx_sp_norm
 *   does not.
 * - H11: a length-1 dot is the plain product, -0.0 kept.
 * - H13: an n > 1 dot is 0.0 + ddot (a -0.0 becomes +0.0); C keeps the 0.0 + because
 *   the build has no -ffast-math (signed zeros forbid folding it).
 * - Every output that numpy memsets is zeroed before the BLAS call, so daxpy (which
 *   accumulates into its output) and beta == 0 calls see the same +0.0 numpy's do. */
#ifndef FX_BLAS_LINKED
#include <dlfcn.h>
#include <gnu/lib-names.h>
#include <link.h>
#endif
#include <math.h>
#include <stdint.h>
#include <string.h>

#include "fidesc_internal.h"

#ifndef FX_BLAS_LINKED
#if !defined(NPL_PATH) || !defined(SPL_PATH)
#error "NPL_PATH and SPL_PATH come from the Makefile (OBDEFS, build/obj/fx/blas.o only)"
#endif
#if !defined(RTLD_DEEPBIND) || !defined(RTLD_DEFAULT)
#error "RTLD_DEEPBIND and RTLD_DEFAULT come from glibc's dlfcn.h with _GNU_SOURCE (FX_CPPFLAGS)"
#endif
#endif

/* POSIX guarantees that a dlsym result converts to a function pointer; memcpy keeps the
 * conversion free of ISO C warnings and of aliasing assumptions. */
_Static_assert(sizeof(void *) == sizeof(fx_ddot64_fn), "dlsym results must fit a function pointer");

static fx_blas_tab tab;   /* valid iff ready */
static int ready;

#ifndef FX_BLAS_LINKED
static int sym(void *lib, const char *name, void *dst, size_t size)
{
    void *p = dlsym(lib, name);

    if (p == NULL)
        return -1;
    memcpy(dst, &p, size);
    return 0;
}

#define SYM(lib, name, field) sym((lib), (name), &(field), sizeof(field))

/* 1 iff the object of `map`, open as h, defines `name` itself. dlsym also answers with a
 * dependency's definition (another map) and, for an executable, with the PLT entry it
 * keeps for a function it imports and takes the address of: an undefined symbol that has
 * an address (the venv python has one for malloc and one for free). Neither is a
 * definition. For an IFUNC symbol dlsym answers with the function its resolver returned,
 * which no symbol of the object need cover (entry == NULL): that is one. Not seen: an
 * IFUNC symbol whose resolver answers with an address outside the object. */
static int defines(void *h, const struct link_map *map, const char *name)
{
    void *addr = dlsym(h, name), *owner = NULL, *entry = NULL;
    Dl_info info;

    return addr != NULL && dladdr1(addr, &info, &owner, RTLD_DL_LINKMAP) != 0
           && owner == (const void *) map && dladdr1(addr, &info, &entry, RTLD_DL_SYMENT) != 0
           && (entry == NULL || ((const ElfW(Sym) *) entry)->st_shndx != SHN_UNDEF);
}

/* 1 iff the malloc family of the global scope is libc's own: no object that precedes
 * libc in the search order (the executable, a preloaded library, an earlier DT_NEEDED;
 * the load order of the link maps) defines malloc, calloc, realloc or free. 0 also when
 * that cannot be established: the executable or libc is not found, libc does not follow
 * the executable, or an object between them cannot be reopened to be asked. */
static int libc_allocator(void)
{
    static const char *const family[] = {"malloc", "calloc", "realloc", "free"};
    void *prog = dlopen(NULL, RTLD_LAZY), *libc = dlopen(LIBC_SO, RTLD_LAZY | RTLD_NOLOAD);
    struct link_map *map = NULL, *end = NULL;
    int own = prog != NULL && libc != NULL && dlinfo(prog, RTLD_DI_LINKMAP, &map) == 0
              && dlinfo(libc, RTLD_DI_LINKMAP, &end) == 0;

    while (own && map != end) {
        /* the vDSO has a name without a slash and no file to open: it is not asked */
        const char *file = map->l_prev != NULL && strchr(map->l_name, '/') != NULL
                           ? map->l_name : NULL;
        void *h = file != NULL ? dlopen(file, RTLD_LAZY | RTLD_NOLOAD)
                  : map->l_prev == NULL ? prog : NULL;
        size_t i;

        if (file != NULL && h == NULL)
            own = 0;   /* a loaded file that cannot be reopened: not established */
        for (i = 0; h != NULL && i < sizeof(family) / sizeof(family[0]); i++)
            if (defines(h, map, family[i]))
                own = 0;
        if (h != NULL && h != prog)
            dlclose(h);
        map = map->l_next;
        if (map == NULL)
            own = 0;   /* libc does not follow the executable: not established */
    }
    if (libc != NULL)
        dlclose(libc);
    if (prog != NULL)
        dlclose(prog);
    return own;
}

/* RTLD_DEEPBIND, or 0 in a process where the flag does harm (header comment, first item).
 * - The sanitizer runtimes that intercept dlopen end the process when the interceptor
 *   (__interceptor_dlopen) is passed the flag (sanitizer_common CheckNoDeepBind;
 *   google/sanitizers issue 611).
 * - An object opened with the flag, and every library that dlopen loads for it, binds
 *   libc's malloc family directly, whatever allocator the process uses, while what libc
 *   allocates on its behalf (the bundled libgfortran calls strdup) comes from the
 *   process's. With an interposed allocator the two families meet when that libgfortran
 *   cleans up at exit and frees with glibc. That is undefined: it ended the process
 *   inside glibc's free() with a LeakSanitizer runtime and with a preloaded TBB malloc
 *   proxy, and went unnoticed with a preloaded jemalloc.
 * Without the flag the builds bind as any RTLD_LOCAL object: global scope first. */
static int fx_deepbind(void)
{
    if (dlsym(RTLD_DEFAULT, "__interceptor_dlopen") != NULL || !libc_allocator())
        return 0;
    return RTLD_DEEPBIND;
}

int fx_blas_init_paths(const char *npl_path, const char *spl_path)
{
    fx_blas_tab t;
    int flags;

    if (ready)
        return FIDES_OK;   /* the first successful init wins for the whole process */
    if (npl_path == NULL || spl_path == NULL || strlen(npl_path) >= sizeof(t.npl_path)
        || strlen(spl_path) >= sizeof(t.spl_path))
        return FIDES_ERR_BLAS;
    memset(&t, 0, sizeof(t));
    strcpy(t.npl_path, npl_path);
    strcpy(t.spl_path, spl_path);
    flags = RTLD_NOW | RTLD_LOCAL | fx_deepbind();
    t.npl = dlopen(npl_path, flags);
    t.spl = dlopen(spl_path, flags);
    if (t.npl == NULL || t.spl == NULL
        || SYM(t.npl, "scipy_openblas_get_corename64_", t.npl_corename)
        || SYM(t.npl, "scipy_openblas_get_config64_", t.npl_config)
        || SYM(t.spl, "scipy_openblas_get_corename", t.spl_corename)
        || SYM(t.spl, "scipy_openblas_get_config", t.spl_config)
        || SYM(t.npl, "scipy_cblas_ddot64_", t.ddot)
        || SYM(t.npl, "scipy_cblas_dgemv64_", t.dgemv)
        || SYM(t.npl, "scipy_cblas_dsyrk64_", t.dsyrk)
        || SYM(t.npl, "scipy_cblas_daxpy64_", t.daxpy)
        || SYM(t.npl, "scipy_cblas_dgemm64_", t.dgemm)
        || SYM(t.spl, "scipy_dnrm2_", t.dnrm2)
        || SYM(t.spl, "scipy_dsyevr_", t.dsyevr)
        || SYM(t.spl, "scipy_dgesdd_", t.dgesdd)
        || SYM(t.npl, "scipy_dgelsd_64_", t.dgelsd)
        || SYM(t.npl, "scipy_openblas_set_num_threads64_", t.npl_set_num_threads)
        || SYM(t.npl, "scipy_openblas_get_num_threads64_", t.npl_get_num_threads)
        || SYM(t.spl, "scipy_openblas_set_num_threads", t.spl_set_num_threads)
        || SYM(t.spl, "scipy_openblas_get_num_threads", t.spl_get_num_threads)
        || SYM(t.npl, "scipy_dgeev_64_", t.npl_dgeev)
        || SYM(t.spl, "scipy_dgelsd_", t.spl_dgelsd)
        || SYM(t.spl, "scipy_dgelsy_", t.spl_dgelsy)
        || SYM(t.npl, "scipy_dsyevd_64_", t.npl_dsyevd)) {
        if (t.npl != NULL)
            dlclose(t.npl);
        if (t.spl != NULL)
            dlclose(t.spl);
        return FIDES_ERR_BLAS;
    }
    /* Decision P5 (K10): one OpenBLAS thread in both builds is part of the recipe (on
     * fixed inputs, 8 threads change dsyevr bits at n = 300, 500, dgesdd at 300 x 153,
     * dgelsd at 253 x 500; probe_thr2.py). In a Python process these are the instances
     * numpy and scipy loaded, which env.sh already runs with one thread. */
    t.npl_set_num_threads(1);
    t.spl_set_num_threads(1);
    tab = t;
    ready = 1;
    return FIDES_OK;
}

int fx_blas_init(void)
{
    return fx_blas_init_paths(NPL_PATH, SPL_PATH);
}
#else /* FX_BLAS_LINKED */
/* ---- the linked backend (P5 Task A1) --------------------------------------------------
 * Built with -DFX_BLAS_LINKED, fx_blas_init fills the same table from symbols the linker
 * resolves: one LP64 BLAS/LAPACK that the host links (lib_hpcopt: -lopenblas), nothing
 * dlopened, no thread count set or read (the host owns its BLAS). Every symbol name is
 * FX_BLAS_LINKED_PREFIX pasted before the reference name: empty by default (lib_hpcopt),
 * scipy_ in `make linked-check`, which links scipy's LP64 build. The results equal the
 * default backend's within a tolerance only: other kernels, no numpy ILP64 build.
 * - The spl members (dnrm2, dsyevr, dgesdd, spl_dgelsd, spl_dgelsy) already have LP64
 *   types and are assigned the linked symbols directly.
 * - The npl members keep their ILP64 types and get the wrappers below. CBLAS: each 64-bit
 *   integer is cast to int with no check; every caller passes values that were int
 *   (fx_np_dot, fx_np_vecmat, fx_np_matvec, fx_np_gram, fx_np_vecmat_l, fx_np_matmat,
 *   fx_np_subspace_dot below), so the cast is lossless by construction. LAPACK (dgelsd,
 *   dgeev, dsyevd): every scalar integer argument is copied into an int32_t; one that does
 *   not fit sets *info = -(its argument position) and returns without calling LAPACK, so
 *   the caller's own INFO mapping applies. RANK and INFO are widened back. In a workspace
 *   query (LWORK or LIWORK = -1) IWORK is an int32_t local, stored widened into iwork[0];
 *   in a compute call the caller's int64_t IWORK buffer is passed as int32_t *: it is pure
 *   workspace, and its LIWORK elements hold 2 * LIWORK int32_t values.
 * - The hidden CHARACTER lengths stay size_t, literal 1 at the call sites (src/lapack.c). */
#include <limits.h>

#ifndef FX_BLAS_LINKED_PREFIX
#define FX_BLAS_LINKED_PREFIX
#endif
#define FX_LK_CAT2(a, b) a##b
#define FX_LK_CAT(a, b) FX_LK_CAT2(a, b)
#define FX_LK(name) FX_LK_CAT(FX_BLAS_LINKED_PREFIX, name)

/* CBLAS with LP64 integers; the enum arguments are int-sized (OpenBLAS cblas.h). */
double FX_LK(cblas_ddot)(int n, const double *x, int incx, const double *y, int incy);
void FX_LK(cblas_dgemv)(int order, int trans, int m, int n, double alpha, const double *a,
                        int lda, const double *x, int incx, double beta, double *y, int incy);
void FX_LK(cblas_dsyrk)(int order, int uplo, int trans, int n, int k, double alpha,
                        const double *a, int lda, double beta, double *c, int ldc);
void FX_LK(cblas_daxpy)(int n, double alpha, const double *x, int incx, double *y, int incy);
void FX_LK(cblas_dgemm)(int order, int transa, int transb, int m, int n, int k, double alpha,
                        const double *a, int lda, const double *b, int ldb, double beta,
                        double *c, int ldc);
/* Fortran LAPACK with LP64 integers: the parameter lists of fx_dnrm2_32_fn, fx_dsyevr32_fn,
 * fx_dgesdd32_fn, fx_dgelsd32_fn and fx_dgelsy32_fn (the assignments in fx_blas_init check
 * them), and dgeev / dsyevd with the parameters of their 64-bit types narrowed. */
double FX_LK(dnrm2_)(const int32_t *n, const double *x, const int32_t *incx);
void FX_LK(dsyevr_)(const char *jobz, const char *range, const char *uplo, const int32_t *n,
                    double *a, const int32_t *lda, const double *vl, const double *vu,
                    const int32_t *il, const int32_t *iu, const double *abstol, int32_t *m,
                    double *w, double *z, const int32_t *ldz, int32_t *isuppz, double *work,
                    const int32_t *lwork, int32_t *iwork, const int32_t *liwork,
                    int32_t *info, size_t jobz_len, size_t range_len, size_t uplo_len);
void FX_LK(dgesdd_)(const char *jobz, const int32_t *m, const int32_t *n, double *a,
                    const int32_t *lda, double *s, double *u, const int32_t *ldu, double *vt,
                    const int32_t *ldvt, double *work, const int32_t *lwork, int32_t *iwork,
                    int32_t *info, size_t jobz_len);
void FX_LK(dgelsd_)(const int32_t *m, const int32_t *n, const int32_t *nrhs, double *a,
                    const int32_t *lda, double *b, const int32_t *ldb, double *s,
                    const double *rcond, int32_t *rank, double *work, const int32_t *lwork,
                    int32_t *iwork, int32_t *info);
void FX_LK(dgelsy_)(const int32_t *m, const int32_t *n, const int32_t *nrhs, double *a,
                    const int32_t *lda, double *b, const int32_t *ldb, int32_t *jpvt,
                    const double *rcond, int32_t *rank, double *work, const int32_t *lwork,
                    int32_t *info);
void FX_LK(dgeev_)(const char *jobvl, const char *jobvr, const int32_t *n, double *a,
                   const int32_t *lda, double *wr, double *wi, double *vl, const int32_t *ldvl,
                   double *vr, const int32_t *ldvr, double *work, const int32_t *lwork,
                   int32_t *info, size_t jobvl_len, size_t jobvr_len);
void FX_LK(dsyevd_)(const char *jobz, const char *uplo, const int32_t *n, double *a,
                    const int32_t *lda, double *w, double *work, const int32_t *lwork,
                    int32_t *iwork, const int32_t *liwork, int32_t *info, size_t jobz_len,
                    size_t uplo_len);

static double lk_ddot(int64_t n, const double *x, int64_t incx, const double *y, int64_t incy)
{
    return FX_LK(cblas_ddot)((int) n, x, (int) incx, y, (int) incy);
}

static void lk_dgemv(int order, int trans, int64_t m, int64_t n, double alpha, const double *a,
                     int64_t lda, const double *x, int64_t incx, double beta, double *y,
                     int64_t incy)
{
    FX_LK(cblas_dgemv)(order, trans, (int) m, (int) n, alpha, a, (int) lda, x, (int) incx, beta,
                       y, (int) incy);
}

static void lk_dsyrk(int order, int uplo, int trans, int64_t n, int64_t k, double alpha,
                     const double *a, int64_t lda, double beta, double *c, int64_t ldc)
{
    FX_LK(cblas_dsyrk)(order, uplo, trans, (int) n, (int) k, alpha, a, (int) lda, beta, c,
                       (int) ldc);
}

static void lk_daxpy(int64_t n, double alpha, const double *x, int64_t incx, double *y,
                     int64_t incy)
{
    FX_LK(cblas_daxpy)((int) n, alpha, x, (int) incx, y, (int) incy);
}

static void lk_dgemm(int order, int transa, int transb, int64_t m, int64_t n, int64_t k,
                     double alpha, const double *a, int64_t lda, const double *b, int64_t ldb,
                     double beta, double *c, int64_t ldc)
{
    FX_LK(cblas_dgemm)(order, transa, transb, (int) m, (int) n, (int) k, alpha, a, (int) lda,
                       b, (int) ldb, beta, c, (int) ldc);
}

/* 1 and *out = v iff v fits an int32_t, else 0 and *out unchanged. */
static int to32(int64_t v, int32_t *out)
{
    if (v < INT32_MIN || v > INT32_MAX)
        return 0;
    *out = (int32_t) v;
    return 1;
}

/* dgelsd(M 1, N 2, NRHS 3, A 4, LDA 5, B 6, LDB 7, S 8, RCOND 9, RANK 10, WORK 11, LWORK 12,
 * IWORK 13, INFO 14). The query (LWORK = -1) returns the minimum LIWORK in IWORK(1). */
static void lk_dgelsd(const int64_t *m, const int64_t *n, const int64_t *nrhs, double *a,
                      const int64_t *lda, double *b, const int64_t *ldb, double *s,
                      const double *rcond, int64_t *rank, double *work, const int64_t *lwork,
                      int64_t *iwork, int64_t *info)
{
    int32_t M, N, NRHS, LDA, LDB, LWORK, RANK = 0, INFO = 0, IQ = 0;

    if (!to32(*m, &M)) {
        *info = -1;
        return;
    }
    if (!to32(*n, &N)) {
        *info = -2;
        return;
    }
    if (!to32(*nrhs, &NRHS)) {
        *info = -3;
        return;
    }
    if (!to32(*lda, &LDA)) {
        *info = -5;
        return;
    }
    if (!to32(*ldb, &LDB)) {
        *info = -7;
        return;
    }
    if (!to32(*lwork, &LWORK)) {
        *info = -12;
        return;
    }
    if (LWORK == -1) {
        FX_LK(dgelsd_)(&M, &N, &NRHS, a, &LDA, b, &LDB, s, rcond, &RANK, work, &LWORK, &IQ,
                       &INFO);
        iwork[0] = IQ;
    } else {
        FX_LK(dgelsd_)(&M, &N, &NRHS, a, &LDA, b, &LDB, s, rcond, &RANK, work, &LWORK,
                       (int32_t *) (void *) iwork, &INFO);
    }
    *rank = RANK;
    *info = INFO;
}

/* dgeev(JOBVL 1, JOBVR 2, N 3, A 4, LDA 5, WR 6, WI 7, VL 8, LDVL 9, VR 10, LDVR 11, WORK 12,
 * LWORK 13, INFO 14); no IWORK. */
static void lk_dgeev(const char *jobvl, const char *jobvr, const int64_t *n, double *a,
                     const int64_t *lda, double *wr, double *wi, double *vl,
                     const int64_t *ldvl, double *vr, const int64_t *ldvr, double *work,
                     const int64_t *lwork, int64_t *info, size_t jobvl_len, size_t jobvr_len)
{
    int32_t N, LDA, LDVL, LDVR, LWORK, INFO = 0;

    if (!to32(*n, &N)) {
        *info = -3;
        return;
    }
    if (!to32(*lda, &LDA)) {
        *info = -5;
        return;
    }
    if (!to32(*ldvl, &LDVL)) {
        *info = -9;
        return;
    }
    if (!to32(*ldvr, &LDVR)) {
        *info = -11;
        return;
    }
    if (!to32(*lwork, &LWORK)) {
        *info = -13;
        return;
    }
    FX_LK(dgeev_)(jobvl, jobvr, &N, a, &LDA, wr, wi, vl, &LDVL, vr, &LDVR, work, &LWORK, &INFO,
                  jobvl_len, jobvr_len);
    *info = INFO;
}

/* dsyevd(JOBZ 1, UPLO 2, N 3, A 4, LDA 5, W 6, WORK 7, LWORK 8, IWORK 9, LIWORK 10, INFO 11).
 * The query (LWORK or LIWORK = -1) returns the minimum LIWORK in IWORK(1). */
static void lk_dsyevd(const char *jobz, const char *uplo, const int64_t *n, double *a,
                      const int64_t *lda, double *w, double *work, const int64_t *lwork,
                      int64_t *iwork, const int64_t *liwork, int64_t *info, size_t jobz_len,
                      size_t uplo_len)
{
    int32_t N, LDA, LWORK, LIWORK, INFO = 0, IQ = 0;

    if (!to32(*n, &N)) {
        *info = -3;
        return;
    }
    if (!to32(*lda, &LDA)) {
        *info = -5;
        return;
    }
    if (!to32(*lwork, &LWORK)) {
        *info = -8;
        return;
    }
    if (!to32(*liwork, &LIWORK)) {
        *info = -10;
        return;
    }
    if (LWORK == -1 || LIWORK == -1) {
        FX_LK(dsyevd_)(jobz, uplo, &N, a, &LDA, w, work, &LWORK, &IQ, &LIWORK, &INFO, jobz_len,
                       uplo_len);
        iwork[0] = IQ;
    } else {
        FX_LK(dsyevd_)(jobz, uplo, &N, a, &LDA, w, work, &LWORK, (int32_t *) (void *) iwork,
                       &LIWORK, &INFO, jobz_len, uplo_len);
    }
    *info = INFO;
}

static const char *lk_name(void)
{
    return "linked";
}

static void lk_set_threads(int n)
{
    (void) n;
}

static int lk_get_threads(void)
{
    return -1;
}

/* No files to open in this backend. */
int fx_blas_init_paths(const char *npl_path, const char *spl_path)
{
    (void) npl_path;
    (void) spl_path;
    return FIDES_ERR_UNSUPPORTED;
}

/* The table from the linked symbols: paths empty, handles NULL. Idempotent, not
 * thread-safe (as the default backend): call it before starting threads. */
int fx_blas_init(void)
{
    fx_blas_tab t;

    if (ready)
        return FIDES_OK;
    memset(&t, 0, sizeof(t));
    t.npl_corename = lk_name;
    t.npl_config = lk_name;
    t.spl_corename = lk_name;
    t.spl_config = lk_name;
    t.ddot = lk_ddot;
    t.dgemv = lk_dgemv;
    t.dsyrk = lk_dsyrk;
    t.daxpy = lk_daxpy;
    t.dgemm = lk_dgemm;
    t.dnrm2 = FX_LK(dnrm2_);
    t.dsyevr = FX_LK(dsyevr_);
    t.dgesdd = FX_LK(dgesdd_);
    t.dgelsd = lk_dgelsd;
    t.npl_set_num_threads = lk_set_threads;
    t.npl_get_num_threads = lk_get_threads;
    t.spl_set_num_threads = lk_set_threads;
    t.spl_get_num_threads = lk_get_threads;
    t.npl_dgeev = lk_dgeev;
    t.spl_dgelsd = FX_LK(dgelsd_);
    t.spl_dgelsy = FX_LK(dgelsy_);
    t.npl_dsyevd = lk_dsyevd;
    tab = t;
    ready = 1;
    return FIDES_OK;
}
#endif /* FX_BLAS_LINKED */

const fx_blas_tab *fx_blas(void)
{
    return ready ? &tab : NULL;
}

#ifndef FX_BLAS_LINKED
const char *fx_blas_path(int lib)
{
    if (!ready)
        return NULL;
    return lib == FX_NPL ? tab.npl_path : lib == FX_SPL ? tab.spl_path : NULL;
}

const char *fx_blas_corename(int lib)
{
    if (!ready)
        return NULL;
    return lib == FX_NPL ? tab.npl_corename() : lib == FX_SPL ? tab.spl_corename() : NULL;
}

const char *fx_blas_config(int lib)
{
    if (!ready)
        return NULL;
    return lib == FX_NPL ? tab.npl_config() : lib == FX_SPL ? tab.spl_config() : NULL;
}

int fx_blas_num_threads(int lib)
{
    if (!ready)
        return -1;
    return lib == FX_NPL ? tab.npl_get_num_threads()
           : lib == FX_SPL ? tab.spl_get_num_threads() : -1;
}
#else /* FX_BLAS_LINKED: no file, the same name for both builds, the host owns the threads */
const char *fx_blas_path(int lib)
{
    (void) lib;
    return NULL;
}

const char *fx_blas_corename(int lib)
{
    if (!ready)
        return NULL;
    return lib == FX_NPL || lib == FX_SPL ? "linked" : NULL;
}

const char *fx_blas_config(int lib)
{
    if (!ready)
        return NULL;
    return lib == FX_NPL || lib == FX_SPL ? "linked" : NULL;
}

int fx_blas_num_threads(int lib)
{
    (void) lib;
    return -1;
}
#endif /* FX_BLAS_LINKED */

/* n doubles of +0.0. The count is a size_t: an n x n output has more than INT_MAX
 * entries from n = 46341 on, so callers form such a product in size_t, never in int. */
static void zero(double *y, size_t n)
{
    memset(y, 0, n * sizeof(double));
}

double fx_np_dot(int n, const double *x, int incx, const double *y, int incy)
{
    double sum;

    if (n == 0)
        return 0.0;          /* scalar branch with l == 0: the zeroed output */
    if (n == 1)
        return x[0] * y[0];  /* scalar branch, l == 1: *ap2 * *ap1, ap2 = x after the swap (H11) */
    /* column . column: DOUBLE_dot, `double sum = 0.; sum += cblas_ddot(chunk, ...)` (H13).
     * NPY_CBLAS_CHUNK = NPY_MAX_INTP for the ILP64 build (npy_cblas.h: CBLAS_INT_MAX =
     * NPY_MAX_INT64), so an int-sized n is one ddot call. */
    sum = 0.0;
    sum += tab.ddot(n, x, incx, y, incy);
    return sum;
}

double fx_np_norm(int n, const double *x, int incx, double *work)
{
    const double *r = x;
    int i;

    /* numpy.linalg.norm (ord=None, 1-D): x = x.ravel(order='K'); sqnorm = x.dot(x);
     * ret = sqrt(sqnorm). ravel('K') of a strided view is a contiguous copy. */
    if (incx != 1) {
        for (i = 0; i < n; i++)
            work[i] = x[(int64_t) i * incx];
        r = work;
    }
    return sqrt(fx_np_dot(n, r, 1, r, 1));
}

double fx_sp_norm(int n, const double *x)
{
    int32_t n32 = (int32_t) n, one = 1;

    /* scipy.linalg.norm: `if a.size and ...: nrm2 = get_blas_funcs('nrm2', ...,
     * ilp64='preferred'); return nrm2(a)`, else np.linalg.norm of the empty array. */
    if (n == 0)
        return 0.0;
    return tab.dnrm2(&n32, x, &one);
}

/* minimize.py:73 grad=res.T.dot(sres) */
void fx_np_vecmat(int m, int n, const double *r, const double *A, double *y)
{
    if (m == 1 && n == 1) {
        y[0] = r[0] * A[0];   /* scalar . scalar, l == 1: ap2 = r after the swap */
        return;
    }
    if (m == 1) {             /* scalar . row: daxpy(l = n, *ap2, ap1, row stride, out, 1) */
        zero(y, n);
        tab.daxpy(n, r[0], A, 1, y, 1);
        return;
    }
    if (n == 1) {             /* column . column: DOUBLE_dot */
        y[0] = fx_np_dot(m, r, 1, A, 1);
        return;
    }
    zero(y, n);               /* vector . matrix: gemv(ap2 C-contiguous, CblasTrans) */
    tab.dgemv(FX_CBLAS_ROWMAJOR, FX_CBLAS_TRANS, m, n, 1.0, A, n, r, 1, 0.0, y, 1);
}

void fx_np_matvec(int layout, int m, int n, const double *A, const double *x, int incx,
                  double *y)
{
    if (m == 1 && n == 1) {
        y[0] = A[0] * x[0];   /* scalar . scalar, l == 1: ap2 = A after the swap */
        return;
    }
    if (n == 1) {             /* column . scalar: daxpy(l = m, x[0], A, 1, out, 1) on the
                               * contiguous column (numpy's strided call: same bits) */
        zero(y, m);
        tab.daxpy(m, x[0], A, 1, y, 1);
        return;
    }
    if (m == 1) {             /* row . column: DOUBLE_dot over the row (stride 1 in both layouts) */
        y[0] = fx_np_dot(n, A, 1, x, incx);
        return;
    }
    zero(y, m);               /* matrix . vector: C-contiguous -> RowMajor, else ColMajor (H2) */
    if (layout == FX_ROW)
        tab.dgemv(FX_CBLAS_ROWMAJOR, FX_CBLAS_NOTRANS, m, n, 1.0, A, n, x, incx, 0.0, y, 1);
    else
        tab.dgemv(FX_CBLAS_COLMAJOR, FX_CBLAS_NOTRANS, m, n, 1.0, A, m, x, incx, 0.0, y, 1);
}

/* minimize.py:74 hess=sres.T.dot(sres) */
void fx_np_gram(int m, int n, const double *A, double *C)
{
    size_t i, j, un = (size_t) n;   /* size_t: n * n passes INT_MAX from n = 46341 on */

    if (m == 1 && n == 1) {
        C[0] = A[0] * A[0];   /* scalar . scalar */
        return;
    }
    if (n == 1) {             /* A.T is a row (1, m), A a column (m, 1): DOUBLE_dot */
        C[0] = fx_np_dot(m, A, 1, A, 1);
        return;
    }
    zero(C, un * un);
    if (m == 1) {
        /* column (n, 1) . row (1, n): the Level 3 branch. Both operands are C- and
         * F-contiguous, so Trans1 = Trans2 = CblasTrans (lda = n, ldb = 1) and the syrk
         * test (Trans1 xor Trans2) fails: gemm(RowMajor, Trans, Trans, L, N, M). */
        tab.dgemm(FX_CBLAS_ROWMAJOR, FX_CBLAS_TRANS, FX_CBLAS_TRANS, n, n, 1, 1.0, A, n, A, 1,
                  0.0, C, n);
        return;
    }
    /* matrix . matrix on one buffer: syrk(Order, Trans1 = CblasTrans (A.T is
     * F-contiguous), N, M, ...) with CblasUpper, then the upper triangle is mirrored. */
    tab.dsyrk(FX_CBLAS_ROWMAJOR, FX_CBLAS_UPPER, FX_CBLAS_TRANS, n, m, 1.0, A, n, 0.0, C, n);
    for (i = 0; i < un; i++)
        for (j = i + 1; j < un; j++)
            C[j * un + i] = C[i * un + j];
}

/* ---- P1b Task 2: the numpy dot shapes of fides/subproblem.py ------------------------
 * (plan docs/plans/2026-11-17-p1b-subproblem.md, Task 2; contract
 * docs/plans/2026-11-17-p1b-interfaces.md §2.1; facts
 * docs/plans/2026-11-17-p1b-scout-facts.md §6.1, §6.3, §6.8, §6.10.)
 * numpy 2.5.4 numpy/_core/src/common/cblasfuncs.c cblas_matrixproduct: the shape class
 * of each operand (:163-185), the output memset to +0.0 (:368-374), then one BLAS call
 * chosen by the pair of classes and by the C/F flags of the operands.
 * P1b-1 lets Task 2 only append to this file, so pyops.h (fx_np_add_reduce) is included
 * here rather than at the top; its include guard makes the position harmless. */
#include "pyops.h"

/* S:28 x.T.dot(q) (and every r.dot(A) of P1b with A in either layout).
 * numpy cblasfuncs.c cblas_matrixproduct, facts §6.1 items 4-7, §6.3, D1, D7, D8:
 * :163-185 the shape classes; :262-280 a SCALAR left operand swapped to the right and
 * the stride of the other one; :368-380 the output memset to +0.0 and the zero-size
 * return; :393-396 the l == 1 product *ap2 * *ap1 (left[0] * right[0] after the swap);
 * :397-402 the daxpy; :544-553 column . column through dotfunc = DOUBLE_dot
 * (arraytypes.c.src:3507-3530: sum = 0.; sum += cblas_ddot(n, ip1, is1, ip2, is2));
 * :582-613 vector . matrix, dgemv CblasTrans on the matrix's own order.
 * Hazards: H2/P9, the layout of A picks the dgemv kernel (FX_COL and FX_ROW give
 * different bits for the same logical A: census E3 705 of 3,300 qf calls); H11/O5, the
 * l == 1 product keeps -0.0 and the LEFT operand's NaN payload (r is numpy's left
 * operand); H13, the column . column dot is 0.0 + ddot, and its operand order is
 * numpy's ddot(r, A): with two different NaNs at one index ddot keeps A's payload; the
 * zeroed output turns the -0.0 of a daxpy sum into +0.0 exactly as numpy's memset does
 * (before the dgemv, beta == 0 never reads y: that zero is numpy's memset, kept for
 * literalness). */
void fx_np_vecmat_l(int layout, int m, int n, const double *r, const double *A, double *y)
{
    if (m == 1 && n == 1) {   /* SCALAR . SCALAR, l == 1: left[0] * right[0] (H11, D8) */
        y[0] = r[0] * A[0];
        return;
    }
    if (m == 1) {             /* SCALAR . ROW: daxpy(l = n, r[0], A, row stride 1, out, 1)
                               * into the zeroed output; a 1 x n A is contiguous in both
                               * layouts, and OpenBLAS returns at once for alpha == +-0 */
        zero(y, n);
        tab.daxpy(n, r[0], A, 1, y, 1);
        return;
    }
    if (n == 1) {             /* COL . COL: DOUBLE_dot, 0.0 + ddot (H13); an m x 1 A is
                               * contiguous in both layouts */
        y[0] = fx_np_dot(m, r, 1, A, 1);
        return;
    }
    zero(y, n);               /* COL . MAT: gemv(CblasTrans) on A's own layout (:582-613) */
    if (layout == FX_ROW)
        tab.dgemv(FX_CBLAS_ROWMAJOR, FX_CBLAS_TRANS, m, n, 1.0, A, n, r, 1, 0.0, y, 1);
    else
        tab.dgemv(FX_CBLAS_COLMAJOR, FX_CBLAS_TRANS, m, n, 1.0, A, m, r, 1, 0.0, y, 1);
}

/* S:362 null.T.dot(b).dot(null) (both products), for L, M, N >= 2 and two distinct
 * buffers. numpy cblasfuncs.c cblas_matrixproduct, MAT . MAT :614-696 (facts §6.1
 * item 8): an F-contiguous operand is passed as its C transpose, flagged CblasTrans,
 * with ld = its number of rows; the syrk condition at :685/:688; gemm at :692, the
 * helper :32-58 with ldc = N at :39. The four argument sets are facts D7:
 *   C . C: NoTrans NoTrans lda M ldb N;  C . F: NoTrans Trans lda M ldb M;
 *   F . C: Trans NoTrans lda L ldb N;    F . F: Trans Trans lda L ldb M.
 * Hazards: the Trans flags select OpenBLAS's SMALL_MATRIX_OPT kernels, so a C copy
 * multiplied with NoTrans/NoTrans gives other bits (D7: 8,254, 2,979 and 8,049 of 512,000
 * draws for C.F, F.C, F.F); numpy's dsyrk branch needs two views of ONE buffer with
 * exactly one flagged Trans, never the case here (contract: distinct buffers); the
 * output is memset to +0.0 first as numpy does (:368-374); dgemm with beta == 0 never
 * reads C, so the zeroing is unobservable here and kept for literalness. */
void fx_np_matmat(int la, int lb, int L, int M, int N, const double *A, const double *B,
                  double *C)
{
    int ta = la == FX_ROW ? FX_CBLAS_NOTRANS : FX_CBLAS_TRANS;
    int tb = lb == FX_ROW ? FX_CBLAS_NOTRANS : FX_CBLAS_TRANS;
    int lda = la == FX_ROW ? M : L;
    int ldb = lb == FX_ROW ? N : M;

    zero(C, (size_t) L * (size_t) N);   /* in size_t: L * N passes INT_MAX from 46341^2 on */
    tab.dgemm(FX_CBLAS_ROWMAJOR, ta, tb, L, N, M, 1.0, A, lda, B, ldb, 0.0, C, N);
}

/* S:333 anorm = norm(a, axis=1) for a C-ordered a (m x k). numpy _linalg.py:2820-2821:
 * s = (x.conj() * x).real; ret = add.reduce(s, axis=1); sqrt(ret) (facts §6.8, K9).
 * Hazards: the squares are an elementwise pass of their own, one rounding each (the
 * start "first square + pairwise(rest)" differs: 5,069 and 5,302 of 12,000 rows at
 * k = 8, 9); each row is reduced by numpy's pairwise sum from the identity 0.0
 * (fx_np_add_reduce, pyops.h); a row of -0.0 gives +0.0 because squaring drops the sign
 * ((-0.0) * (-0.0) = +0.0), so the 0.0 + is unobservable on a sum of squares and kept
 * for literalness; C order only: numpy reduces the rows of an F-ordered a in another
 * order (K9: 1,719-1,807 of 2,000 differ at k >= 8); decision P12: two different NaN
 * payloads meeting in the 8-accumulator combine (k >= 8) may keep the other payload than
 * numpy, the result is NaN either way and is only compared at S:337 (cnorm > 0 is
 * false); at k < 8 the sum is sequential on both sides and keeps numpy's payload.
 * work holds k doubles (NULL if k == 0). */
void fx_np_norm_axis1(int m, int k, const double *a, double *out, double *work)
{
    int i, j;

    for (i = 0; i < m; i++) {
        const double *row = a + (size_t) i * (size_t) k;

        for (j = 0; j < k; j++)
            work[j] = row[j] * row[j];
        out[i] = sqrt(fx_np_add_reduce(k, work, 1));
    }
}
/* ======================================================================= */
/* P1c Task 3 -- subspace products of steps.py                              */
/* ======================================================================= */
/* Plan docs/plans/2026-11-19-p1c-steps.md, Task 3; contract
 * docs/plans/2026-11-19-p1c-interfaces-start.md §2.2, §3 rows st:253, st:256, st:281,
 * st:702, st:719. numpy 2.5.4 numpy/_core/src/common/cblasfuncs.c cblas_matrixproduct, read
 * in Task 3 Step 1: the shape classes (:163-185); a scalar left operand swapped to the right
 * (:265-273); the output memset to +0.0 and no BLAS when it is empty or l == 0 (:373-380);
 * with a scalar operand the plain product left[0] * right[0] for l == 1 (:393-396), else
 * daxpy with the element stride of the other operand (:397-403, :275-280); a row or column
 * times a column: DOUBLE_dot, 0.0 + ddot with both element strides (:544-553); matrix .
 * vector: dgemv on the matrix's own order (:554-581); matrix . matrix: dgemm with an F
 * operand flagged Trans (:614-697; never dsyrk, the operands are distinct buffers). Every
 * strided operand goes to BLAS with numpy's own stride: a contiguous copy of the eig column
 * changes chess and cg (test_k1_products_on_a_copy_of_the_eig_column_differ). */
#include <stdlib.h>

/* st:253. k >= 2: matrix . matrix twice; t = shess.dot(subspace) is numpy's C (n, k)
 * output, and subspace.T of an FX_ROW (n, k) is an FX_COL (k, n) and conversely. k == 1,
 * n > 1: matrix . column (dgemv ColMajor: shess is F) then row . column, both with the
 * column's own stride. n == k == 1: two plain products, the left operand first. */
int fx_np_subspace_chess(const fx_subspace *s, const double *shess, double *chess)
{
    int n = s->n, k = s->k;
    double *t;

    if (k == 0)
        return FIDES_OK;               /* a (0, 0) output: no BLAS, nothing written */
    if (n == 1 && k == 1) {           /* scalar . scalar twice (:393-396) */
        double m = shess[0] * s->a[0];
        chess[0] = s->a[0] * m;
        return FIDES_OK;
    }
    t = malloc(sizeof(double) * (size_t) n * (size_t) k);
    if (!t)
        return FIDES_ERR_NOMEM;
    if (k == 1) {
        fx_np_matvec(FX_COL, n, n, shess, s->a, s->colinc, t);
        chess[0] = fx_np_dot(n, s->a, s->colinc, t, 1);
    } else {
        fx_np_matmat(FX_COL, s->layout, n, n, k, shess, s->a, t);
        fx_np_matmat(s->layout == FX_ROW ? FX_COL : FX_ROW, FX_ROW, k, n, k, s->a, t, chess);
    }
    free(t);
    return FIDES_OK;
}

/* st:256, v contiguous (n). k >= 2: matrix . vector on the order of subspace.T
 * (fx_np_matvec). k == 1, n > 1: row . column, 0.0 + ddot with the column's own stride.
 * n == k == 1: the plain product subspace[0] * v[0]. k == 0: a (0,) output, nothing
 * written. */
void fx_np_subspace_tdot(const fx_subspace *s, const double *v, double *out)
{
    int n = s->n, k = s->k;

    if (k == 0)
        return;
    if (k == 1) {
        out[0] = n == 1 ? s->a[0] * v[0] : fx_np_dot(n, s->a, s->colinc, v, 1);
        return;
    }
    fx_np_matvec(s->layout == FX_ROW ? FX_COL : FX_ROW, k, n, s->a, v, 1, out);
}

/* st:281, st:702, st:719, c contiguous (k). k >= 2: matrix . vector on the order of the
 * subspace (fx_np_matvec). k == 1, n > 1: column . scalar, daxpy(n, c[0], column, its own
 * stride, out, 1) into the zeroed out, the call numpy makes (:397-403; OpenBLAS returns at
 * once for c[0] == +-0). n == k == 1: the plain product subspace[0] * c[0]. k == 0: out
 * zeroed, no BLAS (:373-380). */
int fx_np_subspace_dot(const fx_subspace *s, const double *c, double *out)
{
    int n = s->n, k = s->k;

    if (k == 0) {
        zero(out, (size_t) n);
        return FIDES_OK;
    }
    if (k == 1 && n > 1) {
        zero(out, (size_t) n);
        tab.daxpy(n, c[0], s->a, s->colinc, out, 1);
        return FIDES_OK;
    }
    fx_np_matvec(s->layout, n, k, s->a, c, 1, out);
    return FIDES_OK;
}
