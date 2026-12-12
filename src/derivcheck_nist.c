/*
 * --derivcheck-nist mode: dump the NIST StRD derivatives (cost, residuals,
 * Jacobian, gradient) at a batch of points so the Python validation harness
 * (validation/derivcheck/providers/nist.py) can check them against finite
 * differences.
 *
 *   paralleltestbed_CORE --derivcheck-nist <id> <points_in> <out_txt>
 *
 * THROUGH nistfunction, NOT THROUGH THE SEAM. The point of this mode is to
 * validate what the SOLVERS receive, which is whatever the output_function
 * callback puts in the struct for the request flags setcomputeopt_ wrote --
 * the buffers, the sizes, the 2*J^T*R, and the DBL_MAX convention for a point
 * that cannot be evaluated. A dump that called nist_c_ssr_residuals_jacobian
 * directly would validate the C++ port, which benchmarks/nist/test already
 * does ten times over, and would say nothing about the file in between. So the
 * experiment_total is built here exactly as setup_benchmark_hpc builds it and
 * every number below comes out of nistfunction.
 *
 * No MPI. The dispatch in src/main_file.c runs before MPI_Init, so this mode
 * is a plain single-process run and needs no mpirun.
 *
 * points_in : "NP DIM" header, then NP rows of DIM doubles.
 *             NP = 0 (or DIM = 0) is the METADATA QUERY: the file below is
 *             written with its header block and no points, and "DIM <n> M <m>"
 *             goes to stdout. That is how the provider learns the dimension and
 *             the box it has to build its point battery in.
 * out_txt   : the header block
 *
 *               DIM <n> M <m> NP <np>
 *               ID <id> NAME <name> FBST <certified ssr>
 *               LB <n values>
 *               UB <n values>
 *               XBST <n values>          (the certified parameters)
 *
 *             then, per point:
 *
 *               POINT <p>
 *               STATUS <ok|not-evaluable|call-failed>
 *               COST <f>                 value from the (r=1,j=1,g=1) call
 *               COSTONLY <f>             value from the (r=0,j=0,g=0) call
 *               G <n values>             2*J^T*R, the SSQ convention
 *               R <m values>
 *               J <m*n values, COLUMN-MAJOR J[i + j*m]>
 *
 *             A point whose STATUS is not "ok" carries COST and COSTONLY and
 *             NOTHING ELSE: nistfunction hands back size_r = size_j =
 *             size_grad = 0 there, and printing zeros for them would be
 *             inventing derivatives the library never produced.
 *
 * WHY BOTH COST LINES. COST comes from the call that also produced R, J and g;
 * COSTONLY from a second call with every compute_* flag at 0, which is the path
 * the global phase and every derivative-free local solver take. They have to be
 * the same double: the two routes reach the cost through different seam
 * functions (nist_c_ssr_residuals_jacobian and nist_c_ssr), and a family whose
 * reported cost depends on which solver is asking is one where a local search
 * can "improve" on the global phase by rounding. The harness asserts equality
 * bit for bit, and validation/test_nist_bench.c asserts the same thing for the
 * residual route in C.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <float.h>
#include <math.h>

#include <structure_paralleltestbed.h>

#include "nist/nist_capi.h"
#include "nist_bench.h"

void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr);
void deallocateoutputfunction_(output_function *res, void *data);

static void dump_vector(FILE *fo, const char *tag, const double *v, int n)
{
    int i;

    fprintf(fo, "%s", tag);
    for (i = 0; i < n; i++) fprintf(fo, " %.17g", v[i]);
    fprintf(fo, "\n");
}

int run_derivcheck_nist(int argc, char **argv)
{
    experiment_total *exp;
    output_function  *full, *costonly;
    const char *name = NULL, *pin, *pout;
    FILE   *fi, *fo;
    double *x = NULL, *lb = NULL, *ub = NULL, *xbst = NULL;
    double  fbst = 0.0;
    int     id, n = 0, m = 0, np = 0, dimchk = -1, p, i, rc = 0;

    if (argc < 5) {
        fprintf(stderr, "usage: %s --derivcheck-nist <id> <points_in> <out_txt>\n",
                argv[0]);
        return 2;
    }
    id   = atoi(argv[2]);
    pin  = argv[3];
    pout = argv[4];

    if (nist_c_info(id, &n, &m, &name, &fbst) != 0) {
        fprintf(stderr, "[derivcheck-nist] id %d is outside 1..27\n", id);
        return 1;
    }

    /* THE EXPERIMENT, BUILT THE WAY setup_benchmark_hpc BUILDS IT.  calloc for
     * the same reason src/main_file.c calloc's it: every field nobody assigns
     * is read by somebody.  _log = 0 because setup_nist_benchmark refuses
     * anything else for this family, and VTR is deliberately loose so the
     * derived one wins -- neither is used by a dump, and both are set so that
     * this struct is the same struct a run would hand to the callback. */
    exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    if (exp == NULL) { fprintf(stderr, "[derivcheck-nist] out of memory\n"); return 1; }
    exp->test.bench.type = "nist";
    exp->test._log       = 0;
    exp->test.VTR        = 1e300;
    exp->execution.idp   = 0;
    /* first = 0: the banner belongs to a run, and a dump's stdout carries the
     * metadata answer that the provider parses. */
    setup_nist_benchmark(exp, id, 0);

    fi = fopen(pin, "r");
    if (fi == NULL) { perror(pin); free(exp); return 1; }
    if (fscanf(fi, "%d %d", &np, &dimchk) != 2) {
        fprintf(stderr, "[derivcheck-nist] bad header in %s\n", pin);
        fclose(fi); free(exp); return 1;
    }
    if (np > 0 && dimchk != n) {
        fprintf(stderr, "[derivcheck-nist] dim mismatch: file says %d, id %d has %d\n",
                dimchk, id, n);
        fclose(fi); free(exp); return 1;
    }

    fo = fopen(pout, "w");
    if (fo == NULL) { perror(pout); fclose(fi); free(exp); return 1; }

    lb   = (double *) malloc((size_t) n * sizeof(double));
    ub   = (double *) malloc((size_t) n * sizeof(double));
    xbst = (double *) malloc((size_t) n * sizeof(double));
    x    = (double *) malloc((size_t) n * sizeof(double));
    if (lb == NULL || ub == NULL || xbst == NULL || x == NULL) {
        fprintf(stderr, "[derivcheck-nist] out of memory\n");
        rc = 1; goto done;
    }
    /* The box and the certified point come from the SETUP, not from a second
     * read of the seam: min_dom/max_dom are what a run would search in, and if
     * the setup ever stopped copying them the provider would search somewhere
     * else than the solver does. */
    for (i = 0; i < n; i++) {
        lb[i] = exp->test.bench.min_dom[i];
        ub[i] = exp->test.bench.max_dom[i];
    }
    if (nist_c_start(id, 2, xbst) != 0) {
        fprintf(stderr, "[derivcheck-nist] the certified point of id %d is unreadable\n", id);
        rc = 1; goto done;
    }

    fprintf(fo, "DIM %d M %d NP %d\n", n, m, np);
    fprintf(fo, "ID %d NAME %s FBST %.17g\n", id, name ? name : "?", fbst);
    dump_vector(fo, "LB", lb, n);
    dump_vector(fo, "UB", ub, n);
    dump_vector(fo, "XBST", xbst, n);

    if (np <= 0 || dimchk <= 0) {           /* the metadata query */
        printf("DIM %d M %d\n", n, m);
        goto done;
    }

    for (p = 0; p < np; p++) {
        for (i = 0; i < n; i++) {
            if (fscanf(fi, "%lf", &x[i]) != 1) {
                fprintf(stderr, "[derivcheck-nist] short read at point %d\n", p);
                rc = 1; goto done;
            }
        }

        /* fides.gn's request: everything at once, from ONE evaluation. */
        setcomputeopt_(exp, 1, 1, 1, 0, 1);
        full = (output_function *) nistfunction(x, exp);
        /* and the derivative-free request, which is the other route to the
         * cost -- see the header comment. */
        setcomputeopt_(exp, 1, 0, 0, 0, 0);
        costonly = (output_function *) nistfunction(x, exp);
        if (full == NULL || costonly == NULL) {
            fprintf(stderr, "[derivcheck-nist] nistfunction returned NULL at point %d\n", p);
            rc = 1; goto done;
        }

        fprintf(fo, "POINT %d\n", p);
        if (full->size_r == 0 || full->size_j == 0 || full->size_grad == 0) {
            /* The two failures the family keeps apart (see nist_bench.c): NaN
             * from the seam is the CALL failing, 1e300 is the POINT not being
             * evaluable.  nistfunction reports both as DBL_MAX with every size
             * 0 -- correctly, since neither produces a derivative -- so the one
             * extra seam call here is what lets the dump name which it was.  It
             * runs only on the failure path. */
            double probe = nist_c_ssr(id, x);
            fprintf(fo, "STATUS %s\n", isnan(probe) ? "call-failed" : "not-evaluable");
            fprintf(fo, "COST %.17g\n", full->value);
            fprintf(fo, "COSTONLY %.17g\n", costonly->value);
        } else {
            fprintf(fo, "STATUS ok\n");
            fprintf(fo, "COST %.17g\n", full->value);
            fprintf(fo, "COSTONLY %.17g\n", costonly->value);
            dump_vector(fo, "G", full->g, full->size_grad);
            dump_vector(fo, "R", full->R, full->size_r);
            dump_vector(fo, "J", full->J, full->size_j);
        }

        deallocateoutputfunction_(full, exp);
        deallocateoutputfunction_(costonly, exp);
    }
    fprintf(stderr, "[derivcheck-nist] id %d (%s) n=%d m=%d: wrote %d points to %s\n",
            id, name ? name : "?", n, m, np, pout);

done:
    free(lb); free(ub); free(xbst); free(x);
    if (fo != NULL) fclose(fo);
    fclose(fi);
    /* exp is not torn down: the process exits here, and the arrays
     * setup_nist_benchmark allocated have no destroy function of their own that
     * is reachable from this file. */
    free(exp);
    return rc;
}
