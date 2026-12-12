/* validation/test_init_population.c -- layer 1b.
   The initial population COSHADE shares between every rank: rows 1..n_s Sobol,
   n_s+1..2n_s the opposition of the uniform region, the rest uniform, the last
   n_given columns the caller's. Column-major nvar x n0, as the Fortran sees it. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <float.h>
#include <gsl/gsl_rng.h>
#include "init_population.h"
#include "sampling_space.h"

/* sampling_space.c's setup references it; this test never calls the setup. */
void printtranslationmassage(void) { }

static int fails = 0;
#define CHECK(c, msg) do { if (!(c)) { printf("FAIL: %s\n", msg); fails++; } } while (0)
#define AT(X, nvar, i, j) ((X)[(size_t)(j) * (nvar) + (i)])   /* i coord, j column, 0-based */

static void fill_given(double *X, int nvar, int n0, int n_given, const double *lb, const double *ub, gsl_rng *r)
{
    for (int j = n0 - n_given; j < n0; ++j)
        for (int i = 0; i < nvar; ++i)
            AT(X, nvar, i, j) = lb[i] + gsl_rng_uniform(r) * (ub[i] - lb[i]);
}

static void case_small(void)
{
    const int nvar = 3, n0 = 30, n_given = 10, n_s = n0 / 3;
    double lb[3] = {-1.0, 0.0, 2.0}, ub[3] = {1.0, 4.0, 3.0};
    double X[3 * 30], Y[3 * 30];
    int perm[3];
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(r, 7);
    fill_given(X, nvar, n0, n_given, lb, ub, r);
    memcpy(Y, X, sizeof X);
    CHECK(init_population_generate(nvar, n0, n_given, lb, ub, r, X, perm) == 0, "small: returns 0");
    /* GSL Sobol in 3-D starts 0.5,0.5,0.5 / 0.75,0.25,0.75 / 0.25,0.75,0.25, scaled */
    const double s[3][3] = {{0.5,0.5,0.5},{0.75,0.25,0.75},{0.25,0.75,0.25}};
    for (int j = 0; j < 3; ++j)
        for (int i = 0; i < nvar; ++i)
            CHECK(fabs(AT(X,nvar,i,j) - (lb[i] + s[j][i]*(ub[i]-lb[i]))) < 1e-12, "small: Sobol first points");
    /* opposition mirrors the uniform region column by column */
    for (int j = 0; j < n_s; ++j)
        for (int i = 0; i < nvar; ++i)
            CHECK(fabs(AT(X,nvar,i,n_s+j) - (lb[i]+ub[i]-AT(X,nvar,i,2*n_s+j))) < 1e-12, "small: opposition mirror");
    /* the given columns are untouched, everything is inside the box */
    for (int j = n0 - n_given; j < n0; ++j)
        for (int i = 0; i < nvar; ++i)
            CHECK(AT(X,nvar,i,j) == AT(Y,nvar,i,j), "small: given columns untouched");
    for (int j = 0; j < n0; ++j)
        for (int i = 0; i < nvar; ++i)
            CHECK(AT(X,nvar,i,j) >= lb[i] && AT(X,nvar,i,j) <= ub[i], "small: inside the box");
    for (int i = 0; i < nvar; ++i) CHECK(perm[i] == i, "small: identity permutation");
    CHECK(init_population_sobol_blocks(nvar) == 1, "small: one Sobol block");
    gsl_rng_free(r);
}

static void case_block_sobol_and_determinism(void)
{
    const int nvar = 50, n0 = 18 * 50, n_given = 10;
    double lb[50], ub[50];
    for (int i = 0; i < nvar; ++i) { lb[i] = -5.0; ub[i] = 5.0 + i; }
    double *X = malloc(sizeof(double) * nvar * n0), *Z = malloc(sizeof(double) * nvar * n0);
    int perm[50], perm2[50];
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    gsl_rng_set(r, 11); fill_given(X, nvar, n0, n_given, lb, ub, r);
    CHECK(init_population_generate(nvar, n0, n_given, lb, ub, r, X, perm) == 0, "block: returns 0");
    gsl_rng_set(r, 11); fill_given(Z, nvar, n0, n_given, lb, ub, r);
    CHECK(init_population_generate(nvar, n0, n_given, lb, ub, r, Z, perm2) == 0, "block: second run");
    CHECK(memcmp(X, Z, sizeof(double) * nvar * n0) == 0, "block: same seed, same matrix");
    CHECK(memcmp(perm, perm2, sizeof perm) == 0, "block: same seed, same permutation");
    CHECK(init_population_sobol_blocks(nvar) == 2, "block: two Sobol blocks for 50 dims");
    /* perm is a permutation of 0..nvar-1 and is not the identity */
    int seen[50] = {0}, ident = 1;
    for (int i = 0; i < nvar; ++i) { CHECK(perm[i] >= 0 && perm[i] < nvar, "block: perm range"); seen[perm[i]]++; if (perm[i] != i) ident = 0; }
    for (int i = 0; i < nvar; ++i) CHECK(seen[i] == 1, "block: perm is a permutation");
    CHECK(!ident, "block: permutation is shuffled");
    for (int j = 0; j < n0; ++j)
        for (int i = 0; i < nvar; ++i)
            CHECK(X[(size_t)j*nvar+i] >= lb[i] && X[(size_t)j*nvar+i] <= ub[i], "block: inside the box");
    /* the Sobol columns are not all equal to each other: the block generators moved */
    int differ = 0;
    for (int j = 1; j < n0 / 3; ++j) if (memcmp(X + (size_t)j*nvar, X, sizeof(double)*nvar) != 0) differ++;
    CHECK(differ == n0 / 3 - 1, "block: Sobol columns distinct");
    free(X); free(Z); gsl_rng_free(r);
}

/* THE GIVEN COLUMNS ARE IN THE GENERATOR'S SPACE (independent review,
   2026-10-19). With <log_scale> 1 COSHADE draws its population in the sampling
   box of src/method_module/sampling_space.c and maps it to natural coordinates
   afterwards. The opposition block mirrors columns 2n_s .. 3n_s-1, which reach
   into the given columns whenever n_given > n0 mod 3 -- at n0 = 30 with ten
   given columns it mirrors exactly them -- so the given columns must hold the
   probes' DRAWS for the call and their natural points only after it. That
   protocol (coshade.f90) puts every row inside [lb, ub] up to the map's
   rounding; natural points in the given columns -- what coshade.f90 did until
   2026-10 -- put every mirrored row outside. B2's variable 1 (two decades,
   lb > 0) and BBOB's [-5, 5] (lb < 0, shifted). */
static void case_log_scaled(void)
{
    const int nvar = 2, n0 = 30, n_given = 10, n_s = n0 / 3;
    double lb[2] = {0.0088, -5.0}, ub[2] = {0.88, 5.0};
    int want[2] = {1, 1}, outside_new = 0, outside_old = 0, mirror_ok = 1;
    double X[2 * 30], Xold[2 * 30], y[2 * 10], x[2 * 10];
    hpcopt_sampling_space *s = hpcopt_sampling_build(nvar, lb, ub, want);
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);

    CHECK(s != NULL && s->kind[0] == HPCOPT_SAMPLE_LOG && s->kind[1] == HPCOPT_SAMPLE_LOG,
          "log: both variables are sampled in log scale");
    if (s == NULL) { gsl_rng_free(r); return; }
    gsl_rng_set(r, 13);
    /* the probes: a draw y in the sampling box, its natural point x = map(y) */
    for (int k = 0; k < n_given; ++k) {
        for (int i = 0; i < nvar; ++i) y[k * nvar + i] = s->a[i] + gsl_rng_uniform(r) * (s->b[i] - s->a[i]);
        memcpy(x + k * nvar, y + k * nvar, sizeof(double) * nvar);
        hpcopt_sampling_map(s, x + k * nvar);
    }
    /* coshade.f90's protocol: the draws in for the call, the natural points back after it */
    memcpy(X + (size_t) (n0 - n_given) * nvar, y, sizeof y);
    gsl_rng_set(r, 17);
    CHECK(init_population_generate(nvar, n0, n_given, s->a, s->b, r, X, NULL) == 0, "log: returns 0");
    for (int j = 0; j < n_s; ++j)          /* column n_s + j mirrors column 2n_s + j = given column j */
        for (int i = 0; i < nvar; ++i)
            if (AT(X, nvar, i, n_s + j) != s->a[i] + s->b[i] - y[j * nvar + i]) mirror_ok = 0;
    CHECK(mirror_ok, "log: the opposition rows are the mirrors of the probes' draws");
    for (int j = 0; j < n0 - n_given; ++j) hpcopt_sampling_map(s, X + (size_t) j * nvar);
    memcpy(X + (size_t) (n0 - n_given) * nvar, x, sizeof x);
    /* the old protocol: the natural points in for the call */
    memcpy(Xold + (size_t) (n0 - n_given) * nvar, x, sizeof x);
    gsl_rng_set(r, 17);
    CHECK(init_population_generate(nvar, n0, n_given, s->a, s->b, r, Xold, NULL) == 0,
          "log: the old protocol returns 0");
    for (int j = 0; j < n0 - n_given; ++j) hpcopt_sampling_map(s, Xold + (size_t) j * nvar);
    for (int j = 0; j < n0; ++j)
        for (int i = 0; i < nvar; ++i) {
            double tol = 2.0 * DBL_EPSILON * (1.0 + fmax(fabs(s->a[i]), fabs(s->b[i])))
                         * fmax(fabs(lb[i] + s->shift[i]), fabs(ub[i] + s->shift[i]));
            if (!(AT(X, nvar, i, j) >= lb[i] - tol && AT(X, nvar, i, j) <= ub[i] + tol)) outside_new++;
            if (!(AT(Xold, nvar, i, j) >= lb[i] - tol && AT(Xold, nvar, i, j) <= ub[i] + tol)) outside_old++;
        }
    CHECK(outside_new == 0, "log: the probes' draws in the given columns put every row inside [lb, ub]");
    CHECK(outside_old > 0, "log: premise -- natural points in the given columns put mirrored rows outside the box");
    printf("ok  : log_scale 1: the given columns as draws, every row inside the box (natural ones put %d of %d "
           "coordinates outside)\n", outside_old, n0 * nvar);
    hpcopt_sampling_free(s);
    gsl_rng_free(r);
}

static void case_bad_args(void)
{
    double lb[2] = {0,0}, ub[2] = {1,1}, X[8];
    gsl_rng *r = gsl_rng_alloc(gsl_rng_mt19937);
    CHECK(init_population_generate(2, 4, 5, lb, ub, r, X, NULL) == 1, "bad: n_given > n0");
    CHECK(init_population_generate(0, 4, 0, lb, ub, r, X, NULL) == 1, "bad: nvar 0");
    CHECK(init_population_generate(2, 2, 0, lb, ub, r, X, NULL) == 1, "bad: n0 < 3");

    /* n0 = 9 -> n_s = 3, 2*n_s = 6. n_given = 4 -> n_gen = 5 < 6: too many
       given columns for the guard (n0/3 < n_given <= n0). Must return 1. */
    {
        double lb2[2] = {0,0}, ub2[2] = {1,1}, X2[2 * 9];
        int j;
        for (j = 9 - 4; j < 9; ++j) { X2[j*2] = 0.5; X2[j*2+1] = 0.5; }
        CHECK(init_population_generate(2, 9, 4, lb2, ub2, r, X2, NULL) == 1,
              "bad: 2*n_s > n_gen (n0=9, n_given=4)");
    }
    /* Neighbouring valid case: n_given = 3 -> n_gen = 6 = 2*n_s. Must
       return 0 and every column must land inside the box. */
    {
        double lb2[2] = {0,0}, ub2[2] = {1,1}, X2[2 * 9];
        int j, i;
        for (j = 9 - 3; j < 9; ++j) { X2[j*2] = 0.5; X2[j*2+1] = 0.5; }
        CHECK(init_population_generate(2, 9, 3, lb2, ub2, r, X2, NULL) == 0,
              "ok: 2*n_s == n_gen (n0=9, n_given=3)");
        for (j = 0; j < 9; ++j)
            for (i = 0; i < 2; ++i)
                CHECK(X2[j*2+i] >= lb2[i] && X2[j*2+i] <= ub2[i],
                      "ok: 2*n_s == n_gen columns inside the box");
    }
    gsl_rng_free(r);
}

int main(void)
{
    case_small();
    case_block_sobol_and_determinism();
    case_bad_args();
    case_log_scaled();
    if (fails) { printf("test_init_population: FAILED %d\n", fails); return 1; }
    printf("test_init_population: PASSED (0 failures)\n");
    return 0;
}
