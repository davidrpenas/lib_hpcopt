/*
 * --derivcheck mode: dump AMIGO derivatives (cost, residuals, Jacobian,
 * gradient) at a batch of points so the Python validation harness can verify
 * them against finite differences. Runs inside the CORE-linked binary, which
 * is the only process where libAMIGObench.so resolves its HDF5/BLAS symbols.
 *
 * Usage:
 *   paralleltestbed_CORE --derivcheck <bench_id> <points_in> <out_txt>
 *
 * points_in : "NP DIM\n" header, then NP rows of DIM doubles (linear theta).
 *             DIM==0 in the header => just print model dim/m and exit 0.
 * out_txt   : header "DIM <n> M <m> NP <np>", then per point:
 *               POINT <p>
 *               COST <f>
 *               GSTATUS <ok|jacobian-identically-zero|...>
 *               G <n values>     production gradient 2 J^T R (zeros if not ok)
 *               GREF <n values>  the benchmark library's own compute_gradient,
 *                                when it has one; absent otherwise, and
 *                                independent of G by construction.
 *               R <m values>
 *               J <m*n values, column-major>
 */
#include <stdio.h>
#include <stdlib.h>
#include "benchmark_amigo_dl.h"
#include <structure_paralleltestbed.h>

void manage_options(int id, int i);   /* framework, sets thread/model options */
void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr);
void deallocateoutputfunction_(output_function *res, void *data);

/*
 * --derivcheck-flags <bench_id>: integration test of the flag-gated AMIGO eval.
 * Builds a zeroed experiment_total, sets the compute flags exactly as each local
 * solver does via setcomputeopt_, calls the REAL eval fn, and prints which
 * output_function fields get populated. Proves derivatives are computed only for
 * what the active solver requests (and cost-only otherwise).
 */
int run_derivcheck_flags(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: --derivcheck-flags <bench_id>\n"); return 2; }
    int bench_id = atoi(argv[2]);
    const char *so =
        "benchmarks/systemsBiology/biopredynbench-main/source/bin/libAMIGObench.so";
    if (amigo_dl_open(so) != 0) { fprintf(stderr, "cannot open AMIGO so\n"); return 1; }
    manage_options(1, bench_id);
    amigo_dl_load(bench_id);
    int n = amigo_dl_get_dim();

    experiment_total *exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    amigo_eval_fn_t fn = amigo_dl_get_eval_fn();
    double *x = (double *) malloc(n * sizeof(double));
    for (int i = 0; i < n; i++) x[i] = 0.5;

    struct { const char *label; int c, r, j, h, g; } modes[] = {
        {"global/derivfree (cost)", 1,0,0,0,0},
        {"NL2SOL calcr_ (res)",     0,1,0,0,0},
        {"NL2SOL calcj_ (jac)",     0,0,1,0,0},
        /* hess was 1 here, and so was the mode this test claimed to
         * reproduce, but callnlopt_ sets setcomputeopt_(exp1, 1,0,0,0,1)
         * for both NLOPT_LD_LBFGS and NLOPT_LD_VAR1 (localsolvers.c:
         * 798-799): no Hessian is ever asked for on that path. */
        {"LBFGS/VAR1 (grad)",       1,0,0,0,1},
    };
    printf("AMIGO flag-gated eval test (bench=%d dim=%d)\n", bench_id, n);
    printf("%-28s | value | size_r | size_j | size_grad\n", "mode");
    for (unsigned k = 0; k < sizeof(modes)/sizeof(modes[0]); k++) {
        setcomputeopt_(exp, modes[k].c, modes[k].r, modes[k].j, modes[k].h, modes[k].g);
        output_function *o = (output_function *) fn(x, exp);
        printf("%-28s | %s | %6d | %6d | %9d\n", modes[k].label,
               (o->value != 0.0 ? "set" : " 0 "), o->size_r, o->size_j, o->size_grad);
        deallocateoutputfunction_(o, exp);
    }
    free(x); free(exp);
    return 0;
}

int run_derivcheck_amigo(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "usage: %s --derivcheck <bench_id> <points_in> <out_txt>\n", argv[0]);
        return 2;
    }
    int bench_id = atoi(argv[2]);
    const char *pin = argv[3];
    const char *pout = argv[4];
    const char *so =
        "benchmarks/systemsBiology/biopredynbench-main/source/bin/libAMIGObench.so";

    if (amigo_dl_open(so) != 0) {
        fprintf(stderr, "[derivcheck] cannot open %s\n", so);
        return 1;
    }
    manage_options(1, bench_id);
    amigo_dl_load(bench_id);

    int n = amigo_dl_get_dim();
    int m = amigo_dl_size_res();
    fprintf(stderr, "[derivcheck] bench_id=%d dim=%d n_residuals=%d\n", bench_id, n, m);

    FILE *fi = fopen(pin, "r");
    if (!fi) { perror("points_in"); return 1; }
    int np = 0, dimchk = -1;
    if (fscanf(fi, "%d %d", &np, &dimchk) != 2) {
        fprintf(stderr, "[derivcheck] bad header in %s\n", pin); return 1;
    }
    if (dimchk == 0) {   /* info query */
        printf("DIM %d M %d\n", n, m);
        fclose(fi);
        return 0;
    }
    if (dimchk != n) {
        fprintf(stderr, "[derivcheck] dim mismatch: file=%d model=%d\n", dimchk, n);
        return 1;
    }

    FILE *fo = fopen(pout, "w");
    if (!fo) { perror("out_txt"); return 1; }
    fprintf(fo, "DIM %d M %d NP %d\n", n, m, np);

    double *x = (double *) malloc(n * sizeof(double));
    for (int p = 0; p < np; p++) {
        for (int i = 0; i < n; i++) {
            if (fscanf(fi, "%lf", &x[i]) != 1) {
                fprintf(stderr, "[derivcheck] short read at point %d\n", p);
                return 1;
            }
        }
        double f = amigo_dl_cost(x);
        double *R = amigo_dl_residuals(x);
        double *J = amigo_dl_jacobian(x);
        /* B6 only learns how many residuals it has AFTER an evaluation (Score()
         * produces them on every call), so m is re-read here. */
        if (m == 0) { m = amigo_dl_size_res(); }

        /* The gradient reported here has to be the one the solvers receive.
         * evalSBAMIGO_wrapper builds g = 2 J^T R from R and J and never calls
         * the benchmark library's compute_gradient; this dump called exactly
         * that, and it returns NULL for any problem without an AMIGO structure
         * (B6), so the dump printed "G 0 0 ... 0" and the integrity harness
         * reported a false stationary point for a benchmark whose production
         * gradient is perfectly good. Same helper and same verdict on J as the
         * production path, so the two cannot disagree again. */
        int nnf = 0;
        int jstat = amigo_dl_jacobian_status(J, m, n, &nnf);
        const char *gstat;
        double *g = NULL;
        if (!R) {
            gstat = "no-residuals";
        } else if (jstat != AMIGO_J_OK) {
            gstat = amigo_dl_jacobian_status_str(jstat);
        } else {
            g = amigo_dl_grad_from_RJ(R, J, m, n);
            gstat = g ? "ok" : "allocation-failed";
        }
        /* The library's own compute_gradient when it exposes one (B6 does not):
         * an INDEPENDENT computation of the same quantity, so the harness can
         * cross-check 2 J^T R against something that is not itself. No solver
         * ever sees this one. */
        double *gref = amigo_dl_gradient(x);

        fprintf(fo, "POINT %d\nCOST %.17g\n", p, f);
        fprintf(fo, "GSTATUS %s\n", gstat);
        fprintf(fo, "G");
        for (int i = 0; i < n; i++) fprintf(fo, " %.17g", g ? g[i] : 0.0);
        if (gref) {
            fprintf(fo, "\nGREF");
            for (int i = 0; i < n; i++) fprintf(fo, " %.17g", gref[i]);
        }
        fprintf(fo, "\nR");
        for (int i = 0; i < m; i++) fprintf(fo, " %.17g", R ? R[i] : 0.0);
        fprintf(fo, "\nJ");
        for (long i = 0; i < (long) m * n; i++) fprintf(fo, " %.17g", J ? J[i] : 0.0);
        fprintf(fo, "\n");

        free(g); free(gref); free(R); free(J);
    }
    free(x);
    fclose(fi);
    fclose(fo);
    fprintf(stderr, "[derivcheck] wrote %d points to %s\n", np, pout);
    return 0;
}
