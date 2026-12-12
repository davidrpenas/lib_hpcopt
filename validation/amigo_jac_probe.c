/*
 * amigo_jac_probe: the cost, residuals and Jacobian of an AMIGO benchmark of a
 * GIVEN libAMIGObench.so, and finite differences of its residuals, for
 * validation/test_amigo_sensitivities.py.
 *
 * It goes through the entry points the CORE binary uses
 * (src/method_module/benchmark_amigo_dl.c):
 *   cost = evalSBAMIGO_        the global phase and the derivative-free solvers
 *   R    = compute_residuals   calcramigo_: a state-only CVODES solve (NL2SOL's calcr_)
 *   J    = compute_jacobian    calcjamigo_: CVODES forward sensitivities (calcj_)
 * and needs no MPI, no python and no XML. libAMIGObench.so leaves HDF5 1.8.12,
 * GSL and BLAS to its host (it declares only libc), so this is linked like the
 * CORE binary: HDF5 and GSL whole-archive from the vendored tree, -rdynamic,
 * and the system BLAS (see test_amigo_sensitivities.py for the line).
 *
 * usage: amigo_jac_probe <so> <bench_id> <points> <outdir> <mode> [cols hrel]
 *   points  one point per line, "<name> x1 ... xn", natural coordinates
 *   mode    layout  <outdir>/layout.txt only: sizes and integrator settings
 *           cost    "COST <name> <%.17g>" per point
 *           eval    <outdir>/<name>.R.bin and .J.bin (float64, J column-major
 *                   m x n) and an "EVAL" line per point
 *           fd      <outdir>/<name>.fd.bin: central differences of R for the
 *                   columns listed in the file <cols>, step hrel*|x_j| (hrel*1
 *                   for x_j == 0), m x ncols column-major; NaN columns where a
 *                   perturbed point could not be simulated
 *   layout.txt is written in every mode.
 */
#include <dlfcn.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <AMIGO_problem.h>

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void write_bin(const char *dir, const char *name, const char *ext, const double *v, long n)
{
    char p[4096];
    FILE *f;
    snprintf(p, sizeof p, "%s/%s.%s.bin", dir, name, ext);
    f = fopen(p, "wb");
    if (!f || fwrite(v, sizeof(double), (size_t) n, f) != (size_t) n) { perror(p); exit(3); }
    fclose(f);
}

int main(int argc, char **argv)
{
    const char *so, *pts, *dir, *mode;
    int bench, n, m, i, j, *cols = NULL, ncols = 0;
    double hrel = 0, t0, *x;
    char name[256], p[4096];
    void *h;
    FILE *f, *fp;
    AMIGO_problem *A;

    if (argc < 6) {
        fprintf(stderr, "usage: %s <so> <bench_id> <points> <outdir> <mode> [cols hrel]\n", argv[0]);
        return 2;
    }
    so = argv[1]; bench = atoi(argv[2]); pts = argv[3]; dir = argv[4]; mode = argv[5];
    h = dlopen(so, RTLD_NOW | RTLD_GLOBAL);
    if (!h) { fprintf(stderr, "dlopen: %s\n", dlerror()); return 1; }
    int (*load)(int) = (int (*)(int)) dlsym(h, "load_benchmark_SystemBiology");
    double (*cost)(double *) = (double (*)(double *)) dlsym(h, "evalSBAMIGO_");
    double *(*resid)(double *, int, int) = (double *(*)(double *, int, int)) dlsym(h, "compute_residuals");
    double *(*jacob)(double *, int, int) = (double *(*)(double *, int, int)) dlsym(h, "compute_jacobian");
    int (*size_res)(void) = (int (*)(void)) dlsym(h, "return_size_residual");
    int *dimp = (int *) dlsym(h, "dim");
    AMIGO_problem **ap = (AMIGO_problem **) dlsym(h, "amigo");
    if (!load || !cost || !resid || !jacob || !size_res || !dimp || !ap) {
        fprintf(stderr, "%s lacks an AMIGO entry point\n", so);
        return 1;
    }
    load(bench);
    n = *dimp;
    A = *ap;
    if (A == NULL) {
        /* B6 (bench 8) has no AMIGO structure (its own fly model): the cost is
         * all there is, and return_size_residual() would dereference NULL. */
        if (strcmp(mode, "cost")) { fprintf(stderr, "bench %d has no AMIGO structure: cost mode only\n", bench); return 2; }
        fp = fopen(pts, "r");
        if (!fp) { perror(pts); return 3; }
        x = (double *) malloc(sizeof(double) * n);
        while (fscanf(fp, "%255s", name) == 1) {
            for (i = 0; i < n; i++)
                if (fscanf(fp, "%lf", &x[i]) != 1) { fprintf(stderr, "short point %s\n", name); return 2; }
            printf("COST %s %.17g\n", name, cost(x));
        }
        fclose(fp);
        free(x);
        return 0;
    }
    m = size_res();

    snprintf(p, sizeof p, "%s/layout.txt", dir);
    f = fopen(p, "w");
    if (!f) { perror(p); return 3; }
    fprintf(f, "DIM %d M %d NEXP %d\n", n, m, A->n_models);
    for (i = 0; i < A->n_models; i++) {
        AMIGO_model *M = A->amigo_models[i];
        fprintf(f, "EXP %d NOBS %d NTIMES %d NSTATES %d NOPTPARS %d NOPTICS %d RTOL %.17g ATOL %.17g "
                "MAXSTEPS %d MAXERRFAILS %d MAXSTEP %.17g NCONTROLT %d SENSOBSFUNC %d\n",
                i, M->n_observables, M->n_times, M->n_states, M->n_opt_pars, M->n_opt_ics,
                M->reltol, M->atol, M->max_num_steps, M->max_error_test_fails, M->max_step_size,
                M->n_controls_t, M->use_sens_obs_func);
    }
    fclose(f);
    if (!strcmp(mode, "layout")) return 0;

    if (!strcmp(mode, "fd")) {
        if (argc < 8) { fprintf(stderr, "fd needs <cols> <hrel>\n"); return 2; }
        f = fopen(argv[6], "r");
        if (!f) { perror(argv[6]); return 3; }
        cols = (int *) malloc(sizeof(int) * n);
        while (ncols < n && fscanf(f, "%d", &cols[ncols]) == 1) {
            if (cols[ncols] < 0 || cols[ncols] >= n) { fprintf(stderr, "column %d out of range\n", cols[ncols]); return 2; }
            ncols++;
        }
        fclose(f);
        hrel = atof(argv[7]);
    } else if (strcmp(mode, "cost") && strcmp(mode, "eval")) {
        fprintf(stderr, "unknown mode %s\n", mode);
        return 2;
    }

    fp = fopen(pts, "r");
    if (!fp) { perror(pts); return 3; }
    x = (double *) malloc(sizeof(double) * n);
    while (fscanf(fp, "%255s", name) == 1) {
        for (i = 0; i < n; i++)
            if (fscanf(fp, "%lf", &x[i]) != 1) { fprintf(stderr, "short point %s\n", name); return 2; }
        if (!strcmp(mode, "cost")) {
            printf("COST %s %.17g\n", name, cost(x));
        } else if (!strcmp(mode, "eval")) {
            double *R, *J, tj;
            int fails0 = A->n_fails;
            R = resid(x, n, m);
            t0 = now();
            J = jacob(x, n, m);
            tj = now() - t0;
            write_bin(dir, name, "R", R, m);
            write_bin(dir, name, "J", J, (long) m * n);
            /* calcjamigo_ counts a failed sensitivity solve in n_fails (and then
             * returns a zero Jacobian) */
            printf("EVAL %s sens_failed %d seconds %.3f\n", name, A->n_fails > fails0, tj);
            free(R);
            free(J);
        } else {
            double *D = (double *) malloc(sizeof(double) * (size_t) m * ncols);
            int c, bad;
            t0 = now();
            for (c = 0; c < ncols; c++) {
                double xs, hj, xp, xm, *Rp, *Rm;
                j = cols[c];
                xs = x[j];
                hj = hrel * (fabs(xs) > 0 ? fabs(xs) : 1.0);
                x[j] = xs + hj; xp = x[j];
                Rp = resid(x, n, m);
                x[j] = xs - hj; xm = x[j];
                Rm = resid(x, n, m);
                x[j] = xs;
                bad = 0;
                for (i = 0; i < m; i++) {
                    if (fabs(Rp[i]) > 1e300 || fabs(Rm[i]) > 1e300) bad = 1;
                    D[i + (long) c * m] = (Rp[i] - Rm[i]) / (xp - xm);
                }
                if (bad) for (i = 0; i < m; i++) D[i + (long) c * m] = NAN;
                free(Rp);
                free(Rm);
            }
            write_bin(dir, name, "fd", D, (long) m * ncols);
            printf("FD %s columns %d seconds %.1f\n", name, ncols, now() - t0);
            free(D);
        }
        fflush(stdout);
    }
    fclose(fp);
    free(x);
    free(cols);
    return 0;
}
