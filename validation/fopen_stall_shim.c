/* A file-system stall on demand, for block 1de of run_all_tests.sh.
 *
 * Built as a shared object and handed to the ranks of a real run with
 * `mpirun -x LD_PRELOAD=...`. The first fopen()/fopen64() of a path that ENDS
 * with $HPCOPT_STALL_PATH sleeps $HPCOPT_STALL_MS milliseconds and then opens
 * the file as asked; every other call goes straight through. Without both
 * variables the shim does nothing.
 *
 * Why a stall at a file. The saCDE hang of block 1om (2026-11-19) needed a
 * slave to lose about a second inside its first one or two evaluations: the
 * run-time guard then latches on the next one, the initial population is cut
 * to the 1 or 2 points really evaluated, and the DE donor draw had no legal
 * value with so few. The only blocking call in that window is the anytime
 * record, which creates anytime_id<N>.csv at the rank's first new best -- its
 * first evaluation. Holding that fopen() makes the window every time instead
 * of once in seven runs on a loaded login node.
 *
 * The code under test is not touched: no hook in the library, no variable it
 * reads. */
#define _GNU_SOURCE
#include <dlfcn.h>
#include <errno.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef FILE *(*fopen_fn)(const char *, const char *);

static int stalled = 0;

static void maybe_stall(const char *path)
{
    const char *want = getenv("HPCOPT_STALL_PATH");
    const char *ms   = getenv("HPCOPT_STALL_MS");
    size_t lp, lw;
    long v;
    struct timespec ts;

    if (stalled || path == NULL || want == NULL || ms == NULL || want[0] == '\0')
        return;
    lp = strlen(path);
    lw = strlen(want);
    if (lp < lw || strcmp(path + lp - lw, want) != 0)
        return;
    stalled = 1;
    v = strtol(ms, NULL, 10);
    if (v <= 0)
        return;
    ts.tv_sec  = v / 1000;
    ts.tv_nsec = (v % 1000) * 1000000L;
    while (nanosleep(&ts, &ts) == -1 && errno == EINTR)
        ;
}

FILE *fopen(const char *path, const char *mode)
{
    static fopen_fn real = NULL;
    if (real == NULL)
        real = (fopen_fn) dlsym(RTLD_NEXT, "fopen");
    maybe_stall(path);
    return real(path, mode);
}

FILE *fopen64(const char *path, const char *mode)
{
    static fopen_fn real = NULL;
    if (real == NULL)
        real = (fopen_fn) dlsym(RTLD_NEXT, "fopen64");
    maybe_stall(path);
    return real(path, mode);
}
