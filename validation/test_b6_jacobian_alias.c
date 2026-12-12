/*
 * B6'S JACOBIAN DOES NOT WRITE INTO THE CALLER'S POINT (block 1zv).
 *
 * BioPreDyn B6 has no sensitivities, so libAMIGObench.so builds its Jacobian by
 * forward differences (b6_get_jacobian, ggn.c) -- and ggn() truncates the array
 * it is handed IN PLACE to a grid of 1e-5 (x[i] = Trunc(x[i], 5)). b6_get_jacobian
 * calls ggn() on the caller's own array, so a Jacobian request floored the
 * caller's point to that grid. In the natural variant calcj_ hands the objective
 * NL2SOL's iterate itself (hpcopt_eval_point returns x), so every Jacobian moved
 * NL2SOL's point down by up to 1e-5 per coordinate behind its back: 66.9 % of the
 * 30 125 normal-arm dn2gb searches of the 2026-10-20 campaign on B6 returned a
 * point worse than their start, and 0 of 29 531 in the log arm, where the
 * objective gets a fresh copy (negative-variable review, 2026-10-23, e5). The
 * gradient mode reaches the same entry through evalSBAMIGO_compute: fides and
 * fides.gn evaluate a copy of their iterate, which came back floored and is the
 * point they return when a search never improves on its start; nlopt.LBFGS and
 * VAR1 evaluate a scratch point that callnlopt_'s box scaling rebuilds at every
 * call and were never affected.
 *
 * benchmark_amigo_dl.c (compiled in, as the CORE binary compiles it, with
 * ls_budget.c) is driven on the library the run would load -- argv[1], or
 * HPCOPT_AMIGO_SO, which amigo_dl_open prefers -- at a B6 point off that grid,
 * with coordinates next to 0 of both signs:
 *
 *   1. amigo_dl_jacobian(x) leaves x as it was, bit for bit;
 *   2. the evaluator in the Jacobian mode calcj_ sets (compute_jacobian) leaves
 *      x as it was and returns the Jacobian, the same bits as 1;
 *   3. the evaluator in the gradient mode (fides; fides.gn takes the Jacobian
 *      mode) leaves x as it was and returns the gradient;
 *   4. the Jacobian is the one a private copy of x gets (the log variant's
 *      path, where E hands the objective a copy), bit for bit;
 *   5. the cost at the point the gradient-mode evaluator left, taken before
 *      anything restores it -- what fides' caller re-evaluates when a search
 *      returns its start point -- is the cost at x, bit for bit.
 *
 * usage: test_b6_jacobian_alias <libAMIGObench.so>
 * Run from the repository root: B6 reads its data through ./source.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <structure_paralleltestbed.h>
#include <benchmark_amigo_dl.h>
#include <ls_budget.h>

/* ls_budget.c's global guard counts the evaluating ranks; one here. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }

static int failures = 0;

static void check(int cond, const char *what)
{
    printf("%-4s: %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

/* Coordinates of x that differ from x0 (bit for bit), and the largest change. */
static int moved(const double *x, const double *x0, int n, double *dmax)
{
    int i, k = 0;
    *dmax = 0.0;
    for (i = 0; i < n; i++)
        if (memcmp(&x[i], &x0[i], sizeof(double)) != 0) {
            k++;
            if (fabs(x[i] - x0[i]) > *dmax) *dmax = fabs(x[i] - x0[i]);
        }
    return k;
}

int main(int argc, char **argv)
{
    /* B6's box (ggn.c returnlowerbound/returnupperbound): 4 x [10, 30], 29 x [-2, 2], 4 x [5, 15]. */
    const int n_expected = 37;
    double x[37], x0[37], xc[37], dmax;
    double *J1, *Jc;
    double cost0, cost1;
    int i, n, m, k;
    char msg[256];
    experiment_total *exp;
    amigo_eval_fn_t fn;
    output_function *out;

    if (argc < 2) {
        fprintf(stderr, "usage: %s <libAMIGObench.so>  (from the repository root)\n", argv[0]);
        return 2;
    }
    if (amigo_dl_open(argv[1]) != 0) { printf("FAIL: amigo_dl_open(%s)\n", argv[1]); return 1; }
    if (amigo_dl_load(8) < 0) { printf("FAIL: amigo_dl_load(8), B6\n"); return 1; }
    n = amigo_dl_get_dim();
    if (n != n_expected) { printf("FAIL: B6 has %d parameters, expected %d\n", n, n_expected); return 1; }
    m = amigo_dl_size_res();

    /* A point inside the box and off the 1e-5 grid in every coordinate but one: the
       pi * 1e-7 offset keeps each value off the grid, and coordinates 5-8 sit next to
       0 of both signs, where the review's defects live (8 is 0 exactly, on the grid). */
    for (i = 0; i < n; i++) {
        double lo = (i < 4) ? 10.0 : (i < 33) ? -2.0 : 5.0;
        double hi = (i < 4) ? 30.0 : (i < 33) ?  2.0 : 15.0;
        x[i] = lo + (hi - lo) * (0.25 + 0.5 * (double) ((i * 7919) % 101) / 101.0) + 3.14159265e-7;
    }
    x[5] = 3.0e-7; x[6] = -3.0e-7; x[7] = -1.2345678e-6; x[8] = 0.0;
    memcpy(x0, x, sizeof x);
    cost0 = amigo_dl_cost(x);
    k = moved(x, x0, n, &dmax);
    snprintf(msg, sizeof msg, "the cost path leaves x alone (%d coordinates moved), f = %.10g", k, cost0);
    check(k == 0, msg);

    /* 1. amigo_dl_jacobian on the caller's array */
    J1 = amigo_dl_jacobian(x);
    k = moved(x, x0, n, &dmax);
    snprintf(msg, sizeof msg, "amigo_dl_jacobian leaves the caller's x bit for bit (%d of %d coordinates moved,"
             " max |dx| %.3g)", k, n, dmax);
    check(J1 != NULL && k == 0, msg);
    memcpy(x, x0, sizeof x);

    /* 4. the same Jacobian on a private copy (the log variant's path) */
    memcpy(xc, x0, sizeof xc);
    Jc = amigo_dl_jacobian(xc);
    check(J1 != NULL && Jc != NULL && memcmp(J1, Jc, (size_t) m * n * sizeof(double)) == 0,
          "the Jacobian at x is the one a private copy of x gets, bit for bit");

    /* 2. the evaluator in calcj_'s mode */
    exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    fn = amigo_dl_get_eval_fn();
    exp->execution.compute_jacobian = 1;
    out = (output_function *) fn(x, exp);
    k = moved(x, x0, n, &dmax);
    snprintf(msg, sizeof msg, "evalSBAMIGO_wrapper, Jacobian mode (calcj_): x untouched (%d moved, max |dx| %.3g)",
             k, dmax);
    check(k == 0, msg);
    check(out != NULL && out->J != NULL && out->size_j == m * n && J1 != NULL &&
          memcmp(out->J, J1, (size_t) m * n * sizeof(double)) == 0,
          "evalSBAMIGO_wrapper, Jacobian mode: the same Jacobian, bit for bit");
    if (out) { free(out->R); free(out->J); free(out->g); free(out->hess); free(out); }
    memcpy(x, x0, sizeof x);

    /* 3. the evaluator in the gradient mode (fides) */
    exp->execution.compute_jacobian = 0;
    exp->execution.compute_gradient = 1;
    out = (output_function *) fn(x, exp);
    k = moved(x, x0, n, &dmax);
    snprintf(msg, sizeof msg, "evalSBAMIGO_wrapper, gradient mode (fides): x untouched (%d moved, max |dx| %.3g)",
             k, dmax);
    check(k == 0, msg);
    check(out != NULL && out->g != NULL && out->size_grad == n, "evalSBAMIGO_wrapper, gradient mode: a gradient");
    if (out) { free(out->R); free(out->J); free(out->g); free(out->hess); free(out); }

    /* 5. the cost at the point the evaluator left, before x is restored: a fides
       search that never improves on its start returns the start point it handed
       the evaluator, and its caller re-evaluates it */
    cost1 = amigo_dl_cost(x);
    snprintf(msg, sizeof msg, "the cost at the point the gradient-mode evaluator left is the cost at x (%.10g, %.10g)",
             cost0, cost1);
    check(memcmp(&cost0, &cost1, sizeof cost0) == 0, msg);
    memcpy(x, x0, sizeof x);

    free(J1); free(Jc); free(exp);
    amigo_dl_close();
    printf("%s (%d failures)\n", failures ? "FAILED" : "PASSED", failures);
    return failures ? 1 : 0;
}
