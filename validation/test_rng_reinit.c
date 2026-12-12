/* Task 6.7 -- initrngrandomserial_ / initrngrandomparallel_ are called once per
 * SOLVE, not once per process.
 *
 * Every method calls one of them at entry (scattersearch.f90:83, shade.f90:99,
 * sacess.f90:80, coshade.f90:89, acessdist.f90:106, cess.f90:109, essm.f90:105,
 * sacde.f90:82, hyper.f90:80) and execute_Solver is re-entered for every run of
 * a suite, while `exptotal` is created exactly once in main (main_file.c:166).
 * Before the fix both functions overwrote exp1[0].seed and exp1[0].random
 * without freeing what was there, so each solve after the first leaked one
 * gsl_rng (5 000 B) plus the seed array. Over the 60 solves of the noiseBBOB
 * suite that was 300 kB on a single rank, and it grows without bound in a
 * campaign. It was invisible to the sequential task 6.6 because every route
 * there ran ONE solve per process.
 *
 * The two functions are compiled here VERBATIM, extracted from
 * src/method_module/common_solver_operations.c by validation/run_all_tests.sh
 * into initrng.inc -- the same technique the suite already uses for
 * finalize_algorithm and initbestvars. A copy of the code would prove nothing
 * about the code that ships.
 *
 * What is asserted is not "no leak" (a unit test cannot see the heap) but the
 * thing that causes the leak: how many generators were allocated and how many
 * were released. Three calls must release two.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>

/* ---- the fields of experiment_total the two functions touch, and no more.
 * The real header drags in MPI, HDF5 and the whole benchmark tree. */
typedef struct { int dummy; } gsl_rng;
typedef struct {
    double *seed;
    int contadorseed;
    gsl_rng *random;
} experiment_total;

static int n_rng_alloc = 0;
static int n_rng_free  = 0;
static int n_seed_free = 0;

static const int gsl_rng_mt19937_storage = 0;
#define gsl_rng_mt19937 (&gsl_rng_mt19937_storage)

static gsl_rng *gsl_rng_alloc(const int *type) {
    (void) type;
    n_rng_alloc++;
    return (gsl_rng *) calloc(1, sizeof(gsl_rng));
}
static void gsl_rng_free(gsl_rng *r) {
    if (r == NULL) { printf("FAIL: gsl_rng_free(NULL)\n"); exit(1); }
    n_rng_free++;
    free(r);
}
static void gsl_rng_set(gsl_rng *r, unsigned long int s) { (void) r; (void) s; }

/* hpcopt_seed_for is a different function in the same file and is not what is
 * under test; a constant keeps the run deterministic. */
static long hpcopt_seed_for(experiment_total *e, long fallback, int stream, int restart) {
    (void) e; (void) fallback; (void) stream; (void) restart;
    return 12345L;
}

/* Count the seed-array releases too: the generator is the 5 000 B, but the seed
 * array leaked on exactly the same schedule. free() is redirected only around
 * the extracted code. */
static void test_free(void *p) { if (p != NULL) n_seed_free++; free(p); }
#define free(p) test_free(p)

#include "initrng.inc"

#undef free

static int check(const char *what, int got, int want) {
    if (got != want) {
        printf("FAIL: %s = %d, expected %d\n", what, got, want);
        return 1;
    }
    return 0;
}

int main(void) {
    int bad = 0;
    experiment_total e;
    int idp = 0;

    /* main_file.c:166 calloc()s the experiment, so the first call sees NULL in
     * both pointers. The test starts from that state on purpose: a fix that
     * freed unconditionally would be a double-free here, and the stub above
     * turns gsl_rng_free(NULL) into a failure rather than a silent pass. */
    memset(&e, 0, sizeof(e));

    initrngrandomserial_(&e);
    initrngrandomserial_(&e);
    initrngrandomserial_(&e);
    bad |= check("serial: generators allocated", n_rng_alloc, 3);
    bad |= check("serial: generators released", n_rng_free, 2);
    bad |= check("serial: seed arrays released", n_seed_free, 2);
    if (e.random == NULL || e.seed == NULL) {
        printf("FAIL: serial: the live generator/seed were released too\n");
        bad = 1;
    }
    /* The surviving pair belongs to the caller; releasing it here keeps the
     * test itself clean under the sanitizer the rest of the suite may run. */
    gsl_rng_free(e.random);
    free(e.seed);

    n_rng_alloc = n_rng_free = n_seed_free = 0;
    memset(&e, 0, sizeof(e));

    initrngrandomparallel_(&e, &idp);
    initrngrandomparallel_(&e, &idp);
    initrngrandomparallel_(&e, &idp);
    bad |= check("parallel: generators allocated", n_rng_alloc, 3);
    bad |= check("parallel: generators released", n_rng_free, 2);
    bad |= check("parallel: seed arrays released", n_seed_free, 2);
    if (e.random == NULL || e.seed == NULL) {
        printf("FAIL: parallel: the live generator/seed were released too\n");
        bad = 1;
    }
    gsl_rng_free(e.random);
    free(e.seed);

    if (bad == 0)
        printf("PASS: initrng* release the previous generator and seed array\n");
    return bad;
}
