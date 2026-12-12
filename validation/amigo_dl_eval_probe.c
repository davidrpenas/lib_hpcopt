/*
 * amigo_dl_eval_probe: AMIGO points through the CORE binary's own evaluator,
 * evalSBAMIGO_wrapper of src/method_module/benchmark_amigo_dl.c (compiled in,
 * with src/method_module/ls_budget.c), for validation/test_amigo_time_guard.py.
 * It loads a GIVEN libAMIGObench.so with amigo_dl_open -- which hands the
 * library the run's deadline, ls_budget_deadline_passed -- and asks for what a
 * local solver asks for, with the flags setcomputeopt_ sets.
 *
 * usage: amigo_dl_eval_probe <so> <bench_id> <points> <mode> [maxtime]
 *   points   one point per line, "<name> x1 ... xn", natural coordinates
 *   mode     cost | res | jac | grad    (compute_residual / _jacobian / _gradient)
 *   maxtime  arm the run's deadline (ls_budget_deadline_arm) with a <maxtime> of
 *            that many seconds, marked at the start of each evaluation; absent,
 *            no run is armed
 * One line per point:
 *   DLEVAL <name> value <%.17g> R <entries not finite>/<size_r> J <size_j> g <size_grad> seconds <s>
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <structure_paralleltestbed.h>
#include <benchmark_amigo_dl.h>
#include <ls_budget.h>

/* ls_budget.c's global guard counts the evaluating ranks; one here. */
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }

static double now(void)
{
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

int main(int argc, char **argv)
{
    const char *so, *pts, *mode;
    int bench, n, i, k;
    double maxtime = 0.0, *x;
    char name[256];
    FILE *fp;
    experiment_total *exp;
    amigo_eval_fn_t fn;

    if (argc < 5) {
        fprintf(stderr, "usage: %s <so> <bench_id> <points> <cost|res|jac|grad> [maxtime]\n", argv[0]);
        return 2;
    }
    so = argv[1]; bench = atoi(argv[2]); pts = argv[3]; mode = argv[4];
    if (argc > 5) maxtime = atof(argv[5]);
    exp = (experiment_total *) calloc(1, sizeof(experiment_total));
    if (!strcmp(mode, "res")) exp->execution.compute_residual = 1;
    else if (!strcmp(mode, "jac")) exp->execution.compute_jacobian = 1;
    else if (!strcmp(mode, "grad")) exp->execution.compute_gradient = 1;
    else if (strcmp(mode, "cost")) { fprintf(stderr, "unknown mode %s\n", mode); return 2; }
    exp->execution.compute_costfunction = 1;
    exp->test.maxtime = maxtime;

    if (amigo_dl_open(so) != 0) return 1;
    if (amigo_dl_load(bench) < 0) return 1;
    n = amigo_dl_get_dim();
    fn = amigo_dl_get_eval_fn();
    if (maxtime > 0.0) ls_budget_deadline_arm(exp);

    fp = fopen(pts, "r");
    if (!fp) { perror(pts); return 3; }
    x = (double *) malloc(sizeof(double) * n);
    while (fscanf(fp, "%255s", name) == 1) {
        output_function *out;
        double t0;
        int rbad = 0;
        for (i = 0; i < n; i++)
            if (fscanf(fp, "%lf", &x[i]) != 1) { fprintf(stderr, "short point %s\n", name); return 2; }
        if (maxtime > 0.0) ls_budget_mark_start(exp);
        t0 = now();
        out = (output_function *) fn(x, exp);
        for (k = 0; out->R != NULL && k < out->size_r; k++)
            if (!(fabs(out->R[k]) < 1e300)) rbad++;
        printf("DLEVAL %s value %.17g R %d/%d J %d g %d seconds %.3f\n", name, out->value,
               rbad, out->R != NULL ? out->size_r : -1, out->J != NULL ? out->size_j : -1,
               out->g != NULL ? out->size_grad : -1, now() - t0);
        fflush(stdout);
        free(out->R); free(out->J); free(out->g); free(out->hess); free(out);
    }
    fclose(fp);
    free(x);
    ls_budget_deadline_disarm();
    return 0;
}
