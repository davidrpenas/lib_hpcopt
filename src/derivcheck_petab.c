/*
 * --derivcheck-petab <bench_id> <points_in> <out_txt>
 *
 * Standalone dump of PEtab (parPE) cost / residuals / gradient at a batch of
 * points, so the Python harness can verify the adjoint gradient against finite
 * differences of the cost — WITHOUT waiting for the global search to trigger a
 * local search (PEtab evals are ~1.7 s each, so a global run barely reaches the
 * local phase within a queue slot).
 *
 * Same I/O format as --derivcheck (AMIGO): points_in has "NP DIM" then NP rows
 * of DIM doubles; DIM==0 => print model dim and exit. out_txt has per point:
 *   POINT p / COST f / G <dim values> / R <size_r values> / JSTATS <summary of J>
 *
 * JSTATS counts how many columns of the Jacobian are really filled in, which is
 * what decides whether nl2sol.dn2gb can work on each variant. It is measured
 * here, in a tool run by hand, and not with traces on the production path: a
 * run must be determined by its XML.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <unistd.h>
#include "benchmark_cellcycle_petab_dl.h"
#include <structure_paralleltestbed.h>

void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr);
void deallocateoutputfunction_(output_function *res, void *data);

int run_derivcheck_petab(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "usage: %s --derivcheck-petab <bench_id> <points_in> <out_txt>\n", argv[0]);
        return 2;
    }
    int bench_id = atoi(argv[2]);
    const char *pin = argv[3];
    const char *pout = argv[4];
    int cost_only = (argc >= 6 && __builtin_strcmp(argv[5], "cost") == 0);
    const char *so =
        "benchmarks/systemsBiology/lib_cell_cycle_petab/source/bin/lib_cell_cycle_petab_bench.so";

    if (petab_dl_open(so) != 0) { fprintf(stderr, "[derivcheck-petab] cannot open %s\n", so); return 1; }
    petab_dl_set_output_path("/tmp/derivcheck_petab_out");

    char cwd[4096];
    getcwd(cwd, sizeof(cwd));
    chdir("benchmarks/systemsBiology/lib_cell_cycle_petab");
    petab_dl_load(bench_id);
    chdir(cwd);

    int n = petab_dl_get_dim();
    petab_eval_fn_t fn = petab_dl_get_eval_fn();
    fprintf(stderr, "[derivcheck-petab] bench_id=%d dim=%d\n", bench_id, n);

    FILE *fi = fopen(pin, "r");
    if (!fi) { perror("points_in"); return 1; }
    int np = 0, dimchk = -1;
    if (fscanf(fi, "%d %d", &np, &dimchk) != 2) { fprintf(stderr, "bad header\n"); return 1; }
    if (dimchk == 0) { printf("DIM %d\n", n); fclose(fi); return 0; }
    if (dimchk != n) { fprintf(stderr, "dim mismatch file=%d model=%d\n", dimchk, n); return 1; }

    experiment_total *exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    FILE *fo = fopen(pout, "w");
    if (!fo) { perror("out_txt"); return 1; }
    fprintf(fo, "DIM %d NP %d\n", n, np);

    double *x = (double *) malloc(n * sizeof(double));
    for (int p = 0; p < np; p++) {
        for (int i = 0; i < n; i++) {
            if (fscanf(fi, "%lf", &x[i]) != 1) { fprintf(stderr, "short read pt %d\n", p); return 1; }
        }
        /* cost */
        setcomputeopt_(exp, 1, 0, 0, 0, 0);
        output_function *oc = (output_function *) fn(x, exp);
        double f = oc->value;
        deallocateoutputfunction_(oc, exp);
        fprintf(fo, "POINT %d\nCOST %.17g\n", p, f);

        if (cost_only) continue;   /* FD stencil points only need the cost */

        /* gradient (adjoint) */
        setcomputeopt_(exp, 1, 0, 0, 0, 1);
        output_function *og = (output_function *) fn(x, exp);
        /* residuals */
        setcomputeopt_(exp, 0, 1, 0, 0, 0);
        output_function *orr = (output_function *) fn(x, exp);

        /* Jacobian: how many COLUMNS it really carries. That is what decides
         * whether dn2gb can work on this variant. On v3.0.1 a J of the right
         * size (3000x132) was measured with only 19 finite non-zero values and
         * 6000 non-finite ones = exactly 2 columns: the assembly in eval_jac_PL_*
         * writes row[k] only when the parameter mapping resolves, so an almost
         * empty J means that npl or the mapping falls short, not that the point
         * is bad. It is counted here, in the validation harness, and not on the
         * production path. */
        setcomputeopt_(exp, 0, 0, 1, 0, 0);
        output_function *oj = (output_function *) fn(x, exp);
        {
            int sj = oj->size_j;
            int mrows = (n > 0 && sj > 0) ? sj / n : 0;
            int col_vacias = 0, col_nofin = 0, col_utiles = 0;
            if (oj->J && mrows > 0) {
                for (int k = 0; k < n; ++k) {
                    int nz = 0, nf = 0;
                    for (int r = 0; r < mrows; ++r) {
                        double v = oj->J[(size_t) k * mrows + r];
                        if (v != v || v > 1e300 || v < -1e300) nf++;
                        else if (v != 0.0) nz++;
                    }
                    if (nf > 0)      col_nofin++;
                    else if (nz > 0) col_utiles++;
                    else             col_vacias++;
                }
            }
            fprintf(fo, "JSTATS size_j %d rows %d dim %d useful_cols %d nonfinite_cols %d empty_cols %d\n",
                    sj, mrows, n, col_utiles, col_nofin, col_vacias);
            /* Fingerprint of J. A full dump is dim*rows doubles (429000 for
             * v3.0.0), too many to write per point, but a change in the
             * evaluation path has to leave the Jacobian bit for bit as it was,
             * and the three accumulators below are computed in a fixed order,
             * so they are bit-identical when J is. */
            {
                double jsum = 0.0, jsq = 0.0, jmax = 0.0;
                if (oj->J && sj > 0) {
                    for (int k = 0; k < sj; ++k) {
                        double v = oj->J[k];
                        if (v != v) continue;          /* NaNs are counted above */
                        jsum += v;
                        jsq  += v * v;
                        if (fabs(v) > jmax) jmax = fabs(v);
                    }
                }
                fprintf(fo, "JSUM %.17g %.17g %.17g\n", jsum, jsq, jmax);
            }
            fprintf(stderr, "[derivcheck-petab] point %d: J %dx%d -> useful columns=%d "
                    "non-finite=%d empty=%d\n", p, mrows, n, col_utiles, col_nofin, col_vacias);
        }
        deallocateoutputfunction_(oj, exp);

        fprintf(fo, "G");
        for (int i = 0; i < n; i++)
            fprintf(fo, " %.17g", (og->g && og->size_grad == n) ? og->g[i] : 0.0/0.0);
        int sr = orr->size_r;
        fprintf(fo, "\nR");
        for (int i = 0; i < sr; i++) fprintf(fo, " %.17g", orr->R ? orr->R[i] : 0.0);
        fprintf(fo, "\n");

        deallocateoutputfunction_(og, exp);
        deallocateoutputfunction_(orr, exp);
    }
    free(x); free(exp);
    fclose(fi); fclose(fo);
    fprintf(stderr, "[derivcheck-petab] wrote %d points to %s\n", np, pout);
    return 0;
}
