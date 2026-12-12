/*
 * --derivcheck-vep <bench_id> <points_in|auto> <out_txt>
 *
 * Dump of the VEP (pythonNLP) cost, gradient, ||R|| and J^T R at a batch of
 * points, so validation/validate_vep_gradient.py can check the gradient the
 * interface hands to the local solvers WITHOUT running an optimisation.
 *
 * The VEP cost is f = ||R||, so the gradient is g = J^T R / ||R||, and that is
 * what call_to_obj_function_python now builds from one analytic Jacobian call.
 * This tool asks for it exactly as a gradient-based local solver does --
 * setcomputeopt_(exp, 1, 0, 0, 0, 1), the LBFGS/VAR1 setting -- and separately
 * asks for R and J on their own, then forms J^T R here, with its own loop over
 * the column-major layout. The two computations of the same quantity are
 * independent code, so a transposed read, a missing division or a wrong m shows
 * up as a broken identity rather than as two copies of the same mistake.
 *
 * points_in : "NP DIM\n" header then NP rows of DIM doubles, as --derivcheck;
 *             or the literal "auto", which builds 4 points around the module's
 *             params_true: the first ON params_true (where the residuals vanish
 *             exactly, which is what exercises the ||R|| = 0 guard) and three
 *             deterministic perturbations of it. "auto" needs no input file and
 *             gives both runs of the FD comparison the very same points.
 *
 * out_txt   : DIM <n> NP <np> BENCH <id> GRADMODE <analytic|fd>
 *             then per point:
 *               POINT <p>
 *               X <n values>
 *               COST <f>
 *               NORMR <||R||> M <m> SIZEJ <size_j> SIZEG <size_grad>
 *               TIMES cost <s> grad <s> res <s> jac <s>
 *               G <n values>
 *               JTR <n values>
 *
 * HPCOPT_VEP_FD_GRAD=1 in the environment forces the old central-difference
 * gradient; GRADMODE in the header says which path actually ran.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <structure_paralleltestbed.h>
#include <python_interface.h>

#ifdef MPI2
#include <mpi.h>
#endif

void setcomputeopt_(void *exp_, int cosf, int res, int jac, int hess, int gr);
void deallocateoutputfunction_(output_function *res, void *data);

/* Same table as setup_benchmarks_HPC.c: a run and its validation have to load
 * the same module for a bench id. validate_vep_gradient.py compares the two
 * tables, so a new problem added to one and not to the other is a FAIL and not
 * a validation that quietly blesses a module nobody optimises. */
static const struct { int id; const char *module; } vep_modules[] = {
    { 1, "P1_ForwardSimulation_VEPmodel_Sourcelevel" },
    { 2, "P2_ForwardSimulation_VEPmodel_Sensorlevel" },
    { 3, "P3_ForwardSimulation_VEPmodel_Sourcelevel_nopropagation" },
    { 4, "P4_ForwardSimulation_VEPmodel_Sensorlevel_nopropagation" },
    { 5, "P4_ForwardSimulation_VEPmodel_stochastic_estimateTau_Sensorlevel" },
    { 6, "P5_ForwardSimulation_VEPmodel_Sourcelevel_SDE_stiff_withpropagation" },
    { 7, "P6_ForwardSimulation_VEPmodel_Sensorlevel_SDE_stiff_withpropagation" },
    { 8, "P6_ForwardSimulation_VEPmodel_Sensorlevel_SDE_stiff_withpropagation_100sim" },
};

static const char *vep_module_name(int bench_id)
{
    unsigned k;
    for (k = 0; k < sizeof(vep_modules) / sizeof(vep_modules[0]); k++)
        if (vep_modules[k].id == bench_id) return vep_modules[k].module;
    return NULL;
}

static double now_s(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

/*
 * The "auto" points. Point 0 is params_true itself: the observations were
 * generated there, so R is exactly zero and the gradient must come back as an
 * exact zero instead of 0/0. Points 1..3 are perturbations built with cos(),
 * which is deterministic and identical between the analytic and the forced-FD
 * run, so the two dumps are comparable component by component. The amplitudes
 * stay small enough that the Euler forward simulation remains well behaved.
 */
static void auto_point(const double *ref, int n, int p, double *x)
{
    static const double amp[4] = { 0.0, 0.05, 0.10, 0.20 };
    int i;
    for (i = 0; i < n; i++)
        x[i] = ref[i] + amp[p] * cos(2.4 * (double) i + 1.1 * (double) p);
}

int run_derivcheck_vep(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "usage: %s --derivcheck-vep <bench_id> <points_in|auto> <out_txt>\n",
                argv[0]);
        return 2;
    }
    int bench_id = atoi(argv[2]);
    const char *pin = argv[3];
    const char *pout = argv[4];
    const char *module = vep_module_name(bench_id);
    if (module == NULL) {
        fprintf(stderr, "[derivcheck-vep] unknown bench id %d\n", bench_id);
        return 1;
    }

#ifdef MPI2
    /* init_python synchronises the ranks before Py_Initialize, so the MPI
     * world has to exist. main() dispatches here BEFORE its own MPI_Init, so
     * this is the only one. The tool is a single process by design. */
    MPI_Init(&argc, &argv);
#endif

    experiment_total *exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    init_python(module, "cost_function", exp);
    const char *gradmode = python_gradient_is_analytic() ? "analytic" : "fd";

    int n = 0, np = 0;
    double *ref = NULL, *pts = NULL;
    FILE *fi = NULL;

    if (strcmp(pin, "auto") == 0) {
        ref = python_reference_point(&n);
        if (ref == NULL || n <= 0) {
            fprintf(stderr, "[derivcheck-vep] %s does not expose params_true; "
                            "pass an explicit points file\n", module);
            return 1;
        }
        np = 4;
        pts = (double *) malloc((size_t) np * (size_t) n * sizeof(double));
        for (int p = 0; p < np; p++) auto_point(ref, n, p, pts + (size_t) p * n);
    } else {
        fi = fopen(pin, "r");
        if (!fi) { perror("points_in"); return 1; }
        if (fscanf(fi, "%d %d", &np, &n) != 2) {
            fprintf(stderr, "[derivcheck-vep] bad header in %s\n", pin);
            return 1;
        }
        if (n <= 0 || np <= 0) {
            fprintf(stderr, "[derivcheck-vep] header says NP=%d DIM=%d\n", np, n);
            return 1;
        }
        pts = (double *) malloc((size_t) np * (size_t) n * sizeof(double));
        for (int p = 0; p < np; p++) {
            for (int i = 0; i < n; i++) {
                if (fscanf(fi, "%lf", &pts[(size_t) p * n + i]) != 1) {
                    fprintf(stderr, "[derivcheck-vep] short read at point %d\n", p);
                    return 1;
                }
            }
        }
        fclose(fi);
    }

    exp->test.bench.dim = n;
    fprintf(stderr, "[derivcheck-vep] bench=%d module=%s dim=%d points=%d gradient=%s\n",
            bench_id, module, n, np, gradmode);

    FILE *fo = fopen(pout, "w");
    if (!fo) { perror("out_txt"); return 1; }
    fprintf(fo, "DIM %d NP %d BENCH %d GRADMODE %s\n", n, np, bench_id, gradmode);

    double *jtr = (double *) malloc((size_t) n * sizeof(double));
    for (int p = 0; p < np; p++) {
        double *x = pts + (size_t) p * n;
        double t0;

        /* cost only: what the global phase and the derivative-free solvers ask for */
        setcomputeopt_(exp, 1, 0, 0, 0, 0);
        t0 = now_s();
        output_function *oc = (output_function *) call_to_obj_function_python(x, exp);
        double t_cost = now_s() - t0;
        double f = oc->value;
        deallocateoutputfunction_(oc, exp);

        /* cost + gradient: the LBFGS/VAR1 setting, which is what is under test */
        setcomputeopt_(exp, 1, 0, 0, 0, 1);
        t0 = now_s();
        output_function *og = (output_function *) call_to_obj_function_python(x, exp);
        double t_grad = now_s() - t0;

        /* residuals and Jacobian on their own, to rebuild J^T R independently */
        setcomputeopt_(exp, 0, 1, 0, 0, 0);
        t0 = now_s();
        output_function *orr = (output_function *) call_to_obj_function_python(x, exp);
        double t_res = now_s() - t0;

        setcomputeopt_(exp, 0, 0, 1, 0, 0);
        t0 = now_s();
        output_function *oj = (output_function *) call_to_obj_function_python(x, exp);
        double t_jac = now_s() - t0;

        int m = orr->size_r;
        double nrm = 0.0;
        for (int k = 0; k < m; k++) nrm += orr->R[k] * orr->R[k];
        nrm = sqrt(nrm);

        for (int j = 0; j < n; j++) jtr[j] = 0.0;
        if (oj->J != NULL && m > 0 && (long) oj->size_j == (long) m * (long) n) {
            for (int j = 0; j < n; j++) {
                double acc = 0.0;
                for (int k = 0; k < m; k++) acc += oj->J[(size_t) j * m + k] * orr->R[k];
                jtr[j] = acc;
            }
        }

        fprintf(fo, "POINT %d\nX", p);
        for (int i = 0; i < n; i++) fprintf(fo, " %.17g", x[i]);
        fprintf(fo, "\nCOST %.17g\n", f);
        fprintf(fo, "NORMR %.17g M %d SIZEJ %d SIZEG %d\n", nrm, m, oj->size_j, og->size_grad);
        fprintf(fo, "TIMES cost %.4f grad %.4f res %.4f jac %.4f\n",
                t_cost, t_grad, t_res, t_jac);
        fprintf(fo, "G");
        for (int i = 0; i < n; i++)
            fprintf(fo, " %.17g", (og->g && og->size_grad == n) ? og->g[i] : 0.0 / 0.0);
        fprintf(fo, "\nJTR");
        for (int i = 0; i < n; i++) fprintf(fo, " %.17g", jtr[i]);
        fprintf(fo, "\n");
        fflush(fo);

        fprintf(stderr, "[derivcheck-vep] point %d: f=%.10g ||R||=%.10g m=%d "
                        "t_cost=%.2fs t_grad=%.2fs t_jac=%.2fs\n",
                p, f, nrm, m, t_cost, t_grad, t_jac);

        deallocateoutputfunction_(og, exp);
        deallocateoutputfunction_(orr, exp);
        deallocateoutputfunction_(oj, exp);
    }

    fclose(fo);
    free(jtr); free(pts); free(ref);
    fprintf(stderr, "[derivcheck-vep] wrote %d points to %s\n", np, pout);
    /* No end_python(): Py_FinalizeEx with numba's compiled state loaded is a
     * known crash source and there is nothing left to protect -- the process
     * exits here. Same reason the MPI world is left for exit() to reap. */
    return 0;
}
