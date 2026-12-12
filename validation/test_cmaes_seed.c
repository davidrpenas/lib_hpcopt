/* The seed derivation a CMA-ES local search starts from.
 *
 * callcmaes_ called cmaes_init with inseed = 0, and c-cmaes reads a 0 as "pick
 * your own": cmaes_readpara_SupplementDefaults sets
 * seed = labs(100*time(NULL)+clock()) (cmaes.c:2792). So the XML <seed> never
 * reached CMA-ES and no cmaes run in this tree was repeatable -- which is why
 * task 2.13 had to run its whole A/B twice and pool the draws instead of
 * pairing them by seed, and why every cmaes row in the audit tables is a
 * single clock-seeded sample that reads as if the seed had controlled it.
 *
 * callcmaes_ now takes the seed from hpcopt_seed_for, the derivation <seed>
 * already uses for every other random stream in the run (commit 63fdb90),
 * with `restart` counting that rank's local searches so each search gets its
 * own reproducible stream rather than replaying one. This test pins that
 * derivation: the function is extracted VERBATIM from
 * src/method_module/common_solver_operations.c by validation/run_all_tests.sh,
 * so a copy of it cannot stay green while the shipped one rots.
 *
 * What it does NOT cover: that two runs of the binary at the same <seed>
 * really produce the same search. That is a property of the whole program and
 * is evidenced by a login-node rerun (internal note 2026-09-13-phase2-close).
 *
 *   gcc -O0 -o t test_cmaes_seed.c -I<dir with hpcopt_seed_for.inc> \
 *       -I../include -I../include/method_module ... -lm && ./t
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <structure_paralleltestbed.h>

/* The shipped derivation, extracted verbatim. */
#include "hpcopt_seed_for.inc"

/* c-cmaes halves any seed above this until it is below it (cmaes.c:2423). */
#define CMAES_SEED_FOLD 2000000000L

#define RANK_STRIDE   7919L
#define SEARCH_STRIDE 104729L

static int failures = 0;

static void ok(int cond, const char *what)
{
    printf("  %-4s : %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

static int cmp_long(const void *a, const void *b)
{
    long x = *(const long *) a, y = *(const long *) b;
    return (x > y) - (x < y);
}

int main(void)
{
    experiment_total e;
    long *v;
    int rank, search, i, n, distinct;

    memset(&e, 0, sizeof e);

    /* ---- no <seed>: the clock path, untouched -------------------------- */
    e.test.seed_user = 0L;
    ok(hpcopt_seed_for(&e, 777L, 0, 0) == 777L,
       "with no <seed> the fallback is handed back (callcmaes_ passes 0, which "
       "is c-cmaes' own \"seed yourself from the clock\")");
    ok(hpcopt_seed_for(&e, 777L, 3, 9) == 777L,
       "and neither the rank nor the search index can change that");
    /* input_module.c rejects a negative <seed> with exit 44, so this cannot
       arrive -- but 0 is what "no seed" is spelled as, and a negative number
       must not become a seed if the check ever moves. */
    e.test.seed_user = -5L;
    ok(hpcopt_seed_for(&e, 777L, 0, 0) == 777L,
       "a non-positive <seed> is not a seed");

    /* ---- with <seed>: the arithmetic ----------------------------------- */
    e.test.seed_user = 12345L;
    ok(hpcopt_seed_for(&e, 777L, 0, 0) == 12345L,
       "rank 0, first local search: the seed itself");
    ok(hpcopt_seed_for(&e, 999L, 0, 0) == 12345L,
       "and the fallback is then never read");
    ok(hpcopt_seed_for(&e, 777L, 1, 0) == 12345L + RANK_STRIDE,
       "rank 1 is one rank stride (7919) along");
    ok(hpcopt_seed_for(&e, 777L, 0, 1) == 12345L + SEARCH_STRIDE,
       "the second local search of a rank is one search stride (104729) along");
    ok(hpcopt_seed_for(&e, 777L, 2, 3) == 12345L + 2 * RANK_STRIDE + 3 * SEARCH_STRIDE,
       "the two strides add");

    /* ---- determinism, which is the whole point ------------------------- */
    ok(hpcopt_seed_for(&e, 777L, 2, 3) == hpcopt_seed_for(&e, 888L, 2, 3),
       "the same (rank, search) gives the same seed on every call");

    /* ---- and distinctness over a realistic run ------------------------- */
    /* 8 ranks x 2000 local searches each. Both strides are prime, so a
       collision would need the rank difference to be a multiple of 104729;
       checked rather than argued. */
    n = 8 * 2000;
    v = (long *) malloc((size_t) n * sizeof(long));
    if (v == NULL) { printf("  FAIL : out of memory\n"); return 1; }
    i = 0;
    for (rank = 0; rank < 8; rank++)
        for (search = 0; search < 2000; search++)
            v[i++] = hpcopt_seed_for(&e, 0L, rank, search);
    qsort(v, (size_t) n, sizeof(long), cmp_long);
    distinct = 1;
    for (i = 1; i < n; i++)
        if (v[i] == v[i - 1]) distinct = 0;
    ok(distinct,
       "8 ranks x 2000 local searches give 16000 distinct seeds");
    free(v);

    /* ---- the one limit, stated and pinned ------------------------------ */
    /* Past this the fold in cmaes_random_Start applies: still deterministic,
       so a seeded run still repeats, but no longer injective. */
    ok(hpcopt_seed_for(&e, 0L, 0, 19096) < CMAES_SEED_FOLD,
       "19096 local searches on one rank still fit under c-cmaes' 2e9 fold");
    ok(hpcopt_seed_for(&e, 0L, 0, 19097) > CMAES_SEED_FOLD,
       "19097 do not, which is the limit the code comment names");

    printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "PASSED",
           failures, failures == 1 ? "" : "s");
    return failures != 0;
}
