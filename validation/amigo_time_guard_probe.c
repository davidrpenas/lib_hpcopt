/*
 * amigo_time_guard_probe: the run's deadline inside a GIVEN libAMIGObench.so
 * (amigo_set_time_guard, simulate_amigo_model.c), for
 * validation/test_amigo_time_guard.py.
 *
 * It registers a guard of its own -- the question the CORE binary's
 * ls_budget_deadline_passed answers -- and evaluates points through the entry
 * points the CORE binary calls (src/method_module/benchmark_amigo_dl.c):
 *   cost = evalSBAMIGO_        a state-only solve per experiment
 *   R    = compute_residuals   calcramigo_: a state-only solve
 *   J    = compute_jacobian    calcjamigo_: the forward-sensitivity solve
 *
 * usage: amigo_time_guard_probe <so> <bench_id> <points> <outdir> <mode> <guard>
 *   points  one point per line, "<name> x1 ... xn", natural coordinates
 *   mode    hook   "HOOK 1" if the library exports amigo_set_time_guard, else "HOOK 0"
 *           cost   a "COST" line per point
 *           eval   R then J per point: <outdir>/<name>.R.bin and .J.bin (float64, J
 *                  column-major m x n) and an "EVAL" line
 *   guard   none        nothing registered (what the probes and every host but the
 *                       CORE binary see)
 *           never       registered, always "no"
 *           always      registered, always "yes"
 *           after:S     registered, "yes" from S seconds after each call of the
 *                       library began (cost; and R, J each on its own clock)
 * Every line says how many times the guard was asked (asked=), whether it said yes
 * (yes=), and how long the call took (seconds=); a library without
 * amigo_set_time_guard prints "NOHOOK" first and evaluates with nothing registered,
 * so the time an unguarded solve takes is on record too.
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

enum { G_NONE, G_NEVER, G_ALWAYS, G_AFTER };
static int g_kind = G_NONE;
static double g_after = 0.0, g_t0 = 0.0;
static long g_asked = 0;
static int g_yes = 0;

static int guard(void)
{
    int yes = 0;
    g_asked++;
    if (g_kind == G_ALWAYS) yes = 1;
    else if (g_kind == G_AFTER) yes = (now() - g_t0 >= g_after);
    if (yes) g_yes = 1;
    return yes;
}

static void arm(void) { g_asked = 0; g_yes = 0; g_t0 = now(); }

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
    const char *so, *pts, *dir, *mode, *gspec;
    int bench, n, m = 0, i;
    double *x, t0;
    char name[256];
    void *h;
    FILE *fp;
    void (*set_guard)(int (*)(void));

    if (argc < 7) {
        fprintf(stderr, "usage: %s <so> <bench_id> <points> <outdir> <hook|cost|eval> <none|never|always|after:S>\n", argv[0]);
        return 2;
    }
    so = argv[1]; bench = atoi(argv[2]); pts = argv[3]; dir = argv[4]; mode = argv[5]; gspec = argv[6];
    if (!strcmp(gspec, "none")) g_kind = G_NONE;
    else if (!strcmp(gspec, "never")) g_kind = G_NEVER;
    else if (!strcmp(gspec, "always")) g_kind = G_ALWAYS;
    else if (!strncmp(gspec, "after:", 6)) { g_kind = G_AFTER; g_after = atof(gspec + 6); }
    else { fprintf(stderr, "unknown guard %s\n", gspec); return 2; }

    h = dlopen(so, RTLD_NOW | RTLD_GLOBAL);
    if (!h) { fprintf(stderr, "dlopen: %s\n", dlerror()); return 1; }
    set_guard = (void (*)(int (*)(void))) dlsym(h, "amigo_set_time_guard");
    if (!strcmp(mode, "hook")) {
        printf("HOOK %d\n", set_guard != NULL);
        return 0;
    }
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
    if (g_kind != G_NONE) {
        if (set_guard) set_guard(guard);
        else printf("NOHOOK %s has no amigo_set_time_guard: evaluating with nothing registered\n", so);
    }
    load(bench);
    n = *dimp;
    if (*ap == NULL) { fprintf(stderr, "bench %d has no AMIGO structure\n", bench); return 2; }
    m = size_res();
    if (strcmp(mode, "cost") && strcmp(mode, "eval")) { fprintf(stderr, "unknown mode %s\n", mode); return 2; }

    fp = fopen(pts, "r");
    if (!fp) { perror(pts); return 3; }
    x = (double *) malloc(sizeof(double) * n);
    while (fscanf(fp, "%255s", name) == 1) {
        for (i = 0; i < n; i++)
            if (fscanf(fp, "%lf", &x[i]) != 1) { fprintf(stderr, "short point %s\n", name); return 2; }
        if (!strcmp(mode, "cost")) {
            double c;
            arm();
            t0 = now();
            c = cost(x);
            printf("COST %s %.17g seconds %.3f asked %ld yes %d\n", name, c, now() - t0, g_asked, g_yes);
        } else {
            double *R, *J, tr, tj;
            long k, rbad = 0, jnz = 0, jnf = 0;
            int fails0 = (*ap)->n_fails, fails1;
            long asked_r; int yes_r;
            arm();
            t0 = now();
            R = resid(x, n, m);
            tr = now() - t0;
            asked_r = g_asked; yes_r = g_yes;
            fails1 = (*ap)->n_fails;
            arm();
            t0 = now();
            J = jacob(x, n, m);
            tj = now() - t0;
            for (k = 0; k < m; k++) if (!(fabs(R[k]) < 1e300)) rbad++;
            for (k = 0; k < (long) m * n; k++) {
                if (J[k] != J[k] || fabs(J[k]) > 1e300) jnf++;
                else if (J[k] != 0.0) jnz++;
            }
            write_bin(dir, name, "R", R, m);
            write_bin(dir, name, "J", J, (long) m * n);
            /* calcramigo_ and calcjamigo_ count a failed solve in n_fails */
            printf("EVAL %s R_seconds %.3f R_asked %ld R_yes %d R_bad %ld R_failed %d"
                   " J_seconds %.3f J_asked %ld J_yes %d J_nonzero %ld J_nonfinite %ld J_failed %d\n",
                   name, tr, asked_r, yes_r, rbad, fails1 > fails0,
                   tj, g_asked, g_yes, jnz, jnf, (*ap)->n_fails > fails1);
            free(R);
            free(J);
        }
        fflush(stdout);
    }
    fclose(fp);
    free(x);
    return 0;
}
