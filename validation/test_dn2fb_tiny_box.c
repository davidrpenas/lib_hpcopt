/*
 * nl2sol.dn2fb's finite-difference step in a box narrower than the step (block 1zv).
 *
 * dn2fb.f differences coordinate k with the step H = V(DLTFDJ) * max(|x_k|, 1/D_k)
 * (sqrt(eps) by default, D the scale vector). Next to 0 |x_k| is nothing and 1/D_k
 * sets the step; D follows the Jacobian's column norms, and once H is wider than the
 * room on both sides of x_k (x_k - H < lb and x_k + H > ub) neither the forward nor
 * the backward difference fits: dn2fb sets TOOBIG and the whole local search ends
 * with IV(1) = 65. A variable in a box like [0, 1e-7] -- B3 has ten in the natural
 * variant -- can get there (negative-variable review, 2026-10-23, e4). Where the step
 * fits on neither side it is now half the box's width, which one side always holds;
 * where it fits on either side nothing changes. (The IV(1) = 65 that the deterministic
 * B3 runs show comes from the other way to TOOBIG -- a residual that cannot be
 * evaluated at the difference point, shrunk below HLIM -- which this does not touch.)
 *
 * The library's own NL2SOL sources (src_nl2sol, the sub-Makefile's SRC list,
 * compiled with its flags by run_all_tests.sh) driven with NL2SOL_pe's settings
 * (localsolvers.c: divset, RDREQ 0, XFTOL 1e-9, LMAXS 3.1623e-4, D0INIT 0.0046) on
 * a toy least-squares problem with one variable in a tiny box [0, ub]:
 *
 *     r1 = 10 (x3 - x1^2),  r2 = 1 - x1,  r3 = s (x2 - 3e-8 + q x2^2) + 0.05,
 *     x1, x3 in [-2, 2] from (-1.2, 1) (Rosenbrock: tens of Jacobians)
 *
 * and the same problem in the log variant's chart (y2 = ln x2 on [ln eps, ln ub]).
 * The base's results are not constants recorded with one compiler: run_all_tests.sh
 * builds a second NL2SOL whose dn2fb.f is the shipped one without the two statements
 * of the fix, runs this program on it with --print, and hands its lines to this
 * program on the shipped NL2SOL, both built by the same compiler with the same flags:
 *
 *   A. ub = 1e-7, q = 0, natural chart, s = 1e-2 and 1e-4, x2 from 5e-8, 0 and 1e-12:
 *      on the base every one ends with IV(1) = 65 (the step fits on neither side;
 *      checked on the base's lines, so the reference is the unfixed code); now the
 *      search converges (IV(1) in 3..6) to x1 = x3 = 1 with no residual asked for
 *      outside the box;
 *   B. ub = 1e-7, q = 0, every case whose step always fitted (natural chart, s = 1e2
 *      and 1; the log chart, every s): ends as on the base, IV(1), iterations,
 *      residual calls and the final point, bit for bit;
 *   C. ub = 2.5e-8, q = 1e7, natural chart, s = 1e2 and 1, x2 from either bound: the
 *      first difference step of x2 is wider than half the box and fits on one side
 *      (checked), and the search ends as on the base, bit for bit -- a step that fits
 *      is not clamped to half the box.
 *
 * usage: test_dn2fb_tiny_box --print           one line per case, the reference
 *        test_dn2fb_tiny_box <reference file>  the checks against those lines
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

extern void divset_(int *alg, int *iv, int *liv, int *lv, double *v);
extern void dn2fb_(int *n, int *p, double *x, double *b, int *iv, int *liv, int *lv, double *v,
                   int *ui, double *ur, void *data, int *nproc, void *f);

static int g_log = 0;       /* 1: x[1] is y2 = ln x2 */
static double g_s = 1e-2;   /* d r3 / d x2 at x2 = 0 */
static double g_q = 0.0;    /* curvature of r3 in x2 */
static double g_ub = 1e-7;  /* x2 in [0, g_ub] */
static double g_x2start = 0.0;
static int g_nf = 0;
static int g_outside = 0;   /* residual calls at an x2 outside [0, g_ub] (natural chart) */
static double g_h1 = 0.0;   /* the first difference step of x2: x2 asked for - x2 start (natural chart) */

/* calcr_ with the library's signature (localsolvers.c); the trailing arguments are unused. */
int calcr_(int *n, int *p, double *x, int *nf, double *r, int *lty, double *ty, void *exp1, int *stop,
           int *nproc, void *(*ff)(double *, void *))
{
    double x1 = x[0], x2 = g_log ? exp(x[1]) : x[1], x3 = x[2];
    (void) n; (void) p; (void) lty; (void) ty; (void) exp1; (void) nproc; (void) ff; (void) nf;
    *stop = 0;
    g_nf++;
    if (!g_log && (x2 < 0.0 || x2 > g_ub)) g_outside++;
    if (!g_log && g_h1 == 0.0 && x2 != g_x2start) g_h1 = x2 - g_x2start;
    r[0] = 10.0 * (x3 - x1 * x1);
    r[1] = 1.0 - x1;
    r[2] = g_s * (x2 - 3e-8 + g_q * x2 * x2) + 0.05;
    return 1;
}

typedef struct { char group; int logchart; double s, q, ub, x2; } case_t;
typedef struct { int iv1, niter, ncalls, outside; double h1, x[3]; } result_t;

static result_t run(const case_t *c)
{
    int n = 3, p = 3, liv = 82 + 4 * p, lv = 105 + p * (n + 2 * p + 21) + 2 * n, one = 1, nproc = 1;
    int *iv = calloc(liv, sizeof(int)), ui[2] = {0, 0};
    double *v = calloc(lv, sizeof(double)), ty[2] = {0, 0}, x[3], b[6];
    result_t res;
    g_log = c->logchart; g_s = c->s; g_q = c->q; g_ub = c->ub; g_x2start = c->x2;
    g_nf = 0; g_outside = 0; g_h1 = 0.0;
    divset_(&one, iv, &liv, &lv, v);
    iv[14 - 1] = 0; iv[15 - 1] = 0; iv[17 - 1] = 100000; iv[18 - 1] = 100000;
    iv[19 - 1] = 0; iv[20 - 1] = 0; iv[21 - 1] = 0; iv[22 - 1] = 0; iv[23 - 1] = 0; iv[24 - 1] = 0;
    iv[57 - 1] = 0;
    v[34 - 1] = 1e-9; v[36 - 1] = 3.1623e-4; v[40 - 1] = 0.0046;
    b[0] = -2.0; b[1] = 2.0; b[4] = -2.0; b[5] = 2.0; x[2] = 1.0;
    if (c->logchart) { b[2] = log(2.220446049250313e-16); b[3] = log(c->ub); x[1] = log(c->x2); }
    else             { b[2] = 0.0;                        b[3] = c->ub;      x[1] = c->x2; }
    x[0] = -1.2;
    dn2fb_(&n, &p, x, b, iv, &liv, &lv, v, ui, ty, NULL, &nproc, NULL);
    res.iv1 = iv[0]; res.niter = iv[31 - 1]; res.ncalls = g_nf; res.outside = g_outside; res.h1 = g_h1;
    memcpy(res.x, x, sizeof x);
    free(iv); free(v);
    return res;
}

#define MAXC 64
static case_t cases[MAXC];
static int ncases = 0;

static void add(char group, int logchart, double s, double q, double ub, double x2)
{
    case_t c = { group, logchart, s, q, ub, x2 };
    cases[ncases++] = c;
}

static void make_cases(void)
{
    static const double x0s[] = {5e-8, 0.0, 1e-12};
    static const double slog[] = {1e2, 1e0, 1e-2, 1e-4};
    int i, j;
    for (i = 0; i < 2; i++)                      /* A: the step that fits on neither side */
        for (j = 0; j < 3; j++) add('A', 0, i == 0 ? 1e-2 : 1e-4, 0.0, 1e-7, x0s[j]);
    for (i = 0; i < 2; i++)                      /* B: natural chart, the step always fitted */
        for (j = 0; j < 3; j++) add('B', 0, i == 0 ? 1e2 : 1e0, 0.0, 1e-7, x0s[j]);
    for (i = 0; i < 4; i++)                      /* B: the log chart (x2 = 0 has no log image) */
        for (j = 0; j < 3; j++)
            if (x0s[j] != 0.0) add('B', 1, slog[i], 0.0, 1e-7, x0s[j]);
    for (i = 0; i < 2; i++) {                    /* C: a first step in (W/2, W], from either bound */
        add('C', 0, i == 0 ? 1e2 : 1e0, 1e7, 2.5e-8, 0.0);
        add('C', 0, i == 0 ? 1e2 : 1e0, 1e7, 2.5e-8, 2.5e-8);
    }
}

static int failures = 0;

static void check(int cond, const char *what)
{
    printf("%-4s: %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

static int same_bits(double a, double b) { return memcmp(&a, &b, sizeof a) == 0; }

int main(int argc, char **argv)
{
    int k, i;
    char msg[400];
    make_cases();

    if (argc > 1 && !strcmp(argv[1], "--print")) {
        for (k = 0; k < ncases; k++) {
            result_t r = run(&cases[k]);
            printf("%d %d %d %d %d %a %a %a %a\n", k, r.iv1, r.niter, r.ncalls, r.outside, r.h1,
                   r.x[0], r.x[1], r.x[2]);
        }
        return 0;
    }
    if (argc < 2) {
        fprintf(stderr, "usage: %s --print | %s <reference file>\n", argv[0], argv[0]);
        return 2;
    }

    {
        FILE *fp = fopen(argv[1], "r");
        result_t ref[MAXC];
        int nref = 0;
        if (!fp) { printf("FAIL: cannot read the base's reference %s\n", argv[1]); return 1; }
        while (nref < MAXC) {
            int idx;
            result_t *e = &ref[nref];
            if (fscanf(fp, "%d %d %d %d %d %la %la %la %la", &idx, &e->iv1, &e->niter, &e->ncalls, &e->outside,
                       &e->h1, &e->x[0], &e->x[1], &e->x[2]) != 9)
                break;
            if (idx != nref) break;
            nref++;
        }
        fclose(fp);
        snprintf(msg, sizeof msg, "the base's reference has a line per case (%d of %d)", nref, ncases);
        check(nref == ncases, msg);
        if (nref != ncases) { printf("FAILED (%d failures)\n", failures); return 1; }

        printf("dn2fb on r = [10(x3-x1^2), 1-x1, s(x2-3e-8+q x2^2)+.05], x1,x3 in [-2,2] from (-1.2,1), "
               "x2 in [0,ub]\n");
        for (k = 0; k < ncases; k++) {
            const case_t *c = &cases[k];
            const result_t *e = &ref[k];
            result_t r = run(c);
            int same = (r.iv1 == e->iv1 && r.niter == e->niter && r.ncalls == e->ncalls);
            for (i = 0; i < 3; i++) same = same && same_bits(r.x[i], e->x[i]);
            if (c->group == 'A') {
                snprintf(msg, sizeof msg, "A natural chart, s = %.0e, x2 from %.1e: the base ends with IV(1) = 65"
                         " (%d, after %d iterations)", c->s, c->x2, e->iv1, e->niter);
                check(e->iv1 == 65, msg);
                snprintf(msg, sizeof msg, "A natural chart, s = %.0e, x2 from %.1e: converges (IV(1) = %d, %d"
                         " iterations, %d residual calls, x1 = %.6f, x3 = %.6f, x2 = %.3e)", c->s, c->x2, r.iv1,
                         r.niter, r.ncalls, r.x[0], r.x[2], r.x[1]);
                check(r.iv1 >= 3 && r.iv1 <= 6 && fabs(r.x[0] - 1.0) < 1e-4 && fabs(r.x[2] - 1.0) < 1e-4 &&
                      r.x[1] >= 0.0 && r.x[1] <= c->ub, msg);
                snprintf(msg, sizeof msg, "A natural chart, s = %.0e, x2 from %.1e: no residual asked for outside"
                         " the box (%d)", c->s, c->x2, r.outside);
                check(r.outside == 0, msg);
            } else {
                if (c->group == 'C') {
                    double w = c->ub, h = fabs(r.h1);
                    snprintf(msg, sizeof msg, "C natural chart, ub = %.1e, s = %.0e, x2 from %.1e: the first step"
                             " of x2 (%.4e) is wider than half the box and fits", c->ub, c->s, c->x2, h);
                    check(h > 0.5 * w && h <= w && r.outside == 0, msg);
                }
                snprintf(msg, sizeof msg, "%c %s chart, ub = %.1e, s = %.0e, x2 from %.1e: as on the base, bit for"
                         " bit (IV(1) %d/%d, iterations %d/%d, calls %d/%d)", c->group,
                         c->logchart ? "log" : "natural", c->ub, c->s, c->x2, r.iv1, e->iv1, r.niter, e->niter,
                         r.ncalls, e->ncalls);
                check(same, msg);
            }
        }
    }
    printf("%s (%d failures)\n", failures ? "FAILED" : "PASSED", failures);
    return failures ? 1 : 0;
}
