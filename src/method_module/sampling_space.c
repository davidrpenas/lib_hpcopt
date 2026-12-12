/*
 * sampling_space.c -- the box new points are drawn from, and the one map from a
 * draw to a natural point. See include/method_module/sampling_space.h.
 *
 * ARITHMETIC KEPT, NOT REWRITTEN. The box is log(lb) for lb > 0 -- the very call
 * converttolog2_ made -- and log(lb + (1 - lb)) for lb < 0 -- the very expression
 * of the old translated box -- and the map is exp(y), minus the shift only when
 * there is one. That is what keeps B1/B2/B4/B5 (no lb <= 0) bit-identical with
 * the code before natural coordinates: the generators draw the same numbers into
 * the same box and get the same points back.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <float.h>

#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include <def_errors.h>
#include "output.h"
#include "sampling_space.h"

static void sampling_fatal(const char *what)
{
    fprintf(stderr, "%s\n*\t%s\n", error61, what);
    fflush(stderr);
#ifdef MPI2
    {
        int up = 0;
        MPI_Initialized(&up);
        if (up) MPI_Abort(MPI_COMM_WORLD, 61);
    }
#endif
    exit(61);
}

static void log_search_refuse(int code, const char *why);

/* HPCOPT_CHECK_BOX=1 (debug), THE GENERATORS' HALF. Every point G hands back must
   lie in the method's box up to twice the rounding that can put it outside. In the
   natural variant that is [lb, ub] and the map's rounding: for a log variable
   (1 + max|log bound|) * eps * max|bound + shift| -- the bound edge_tol of
   validation/test_sampling_space.c, up to 27 ulps of the bound on the shipped
   boxes -- and eps * max|bound| for a linear one. In the log variant it is the
   sampling box [a, b] and the rounding of the draw itself (draw_tol). A point of
   another space handed to a generator lands far beyond either: COSHADE's
   opposition rows were mirrored from natural points inside the log box until
   2026-10, and the evaluation entry clamped them before the objective's half of
   the checker (evaluationinterface.c, hpcopt_check_box) could see them. Read once
   per process, at setup (hpcopt_setup_sampling_space), before any OpenMP region. */
static int s_map_check = 0;

static void sampling_check_refresh(void)
{
    const char *v = getenv("HPCOPT_CHECK_BOX");
    s_map_check = (v != NULL && strcmp(v, "1") == 0) ? 1 : 0;
}

static double map_tol(const hpcopt_sampling_space *s, int i)
{
    if (s->kind[i] == HPCOPT_SAMPLE_LOG) {
        double big = fmax(fabs(s->a[i]), fabs(s->b[i]));
        double scale = fmax(fabs(s->lb[i] + s->shift[i]), fabs(s->ub[i] + s->shift[i]));
        return 2.0 * DBL_EPSILON * (1.0 + big) * scale;
    }
    return 2.0 * DBL_EPSILON * fmax(fabs(s->lb[i]), fabs(s->ub[i]));
}

/* The log variant keeps the draw itself, y = a + r (b - a) with r in [0, 1): it
   can pass b by the rounding of the product and the sum, under 1.5 eps max|a, b|;
   twice that is the tolerance, as map_tol's is twice its bound. */
static double draw_tol(const hpcopt_sampling_space *s, int i)
{
    return 2.0 * DBL_EPSILON * fmax(fabs(s->a[i]), fabs(s->b[i]));
}

/* !(lo - tol <= x <= hi + tol): a NaN is outside too. The box and the tolerance
   are the method's: [lb, ub] with map_tol for the natural point of a draw,
   [a, b] with draw_tol for a draw the log variant keeps. */
static void sampling_check_point(const experiment_total *exp, const hpcopt_sampling_space *s,
                                 const double *x, const double *lo, const double *hi,
                                 double (*tol_of)(const hpcopt_sampling_space *, int), const char *site)
{
    const char *method = "unknown";
    int i, first = -1, outside = 0;

    for (i = 0; i < s->n; i++) {
        double tol = tol_of(s, i);
        if (!(x[i] >= lo[i] - tol && x[i] <= hi[i] + tol)) {
            if (first < 0) first = i;
            outside++;
        }
    }
    if (outside == 0) return;
    if (exp->methodScatterSearch != NULL && exp->methodScatterSearch->eSSversion != NULL)
        method = exp->methodScatterSearch->eSSversion;
    fprintf(stderr, "%s\n*\tHPCOPT_CHECK_BOX: method %s, site %s, rank %d: %d of %d variable(s) outside "
            "the box beyond the map's rounding; first x[%d] = %.17g, box [%.17g, %.17g]\n",
            error60, method, site, exp->execution.idp, outside, s->n, first, x[first], lo[first], hi[first]);
    fflush(stderr);
#ifdef MPI2
    {
        int up = 0;
        MPI_Initialized(&up);
        if (up) MPI_Abort(MPI_COMM_WORLD, 60);
    }
#endif
    exit(60);
}

void hpcopt_sampling_free(hpcopt_sampling_space *s)
{
    if (s == NULL) return;
    free(s->kind); free(s->shift); free(s->a); free(s->b); free(s->lb); free(s->ub);
    free(s);
}

hpcopt_sampling_space *hpcopt_sampling_build(int n, const double *lb, const double *ub,
                                             const int *want_log)
{
    hpcopt_sampling_space *s;
    int i;

    if (n < 0 || (n > 0 && (lb == NULL || ub == NULL))) return NULL;
    s = (hpcopt_sampling_space *) calloc(1, sizeof *s);
    if (s == NULL) return NULL;
    s->n = n;
    if (n > 0) {
        s->kind  = (int *)    calloc((size_t) n, sizeof(int));
        s->shift = (double *) calloc((size_t) n, sizeof(double));
        s->a     = (double *) calloc((size_t) n, sizeof(double));
        s->b     = (double *) calloc((size_t) n, sizeof(double));
        s->lb    = (double *) calloc((size_t) n, sizeof(double));
        s->ub    = (double *) calloc((size_t) n, sizeof(double));
        if (!s->kind || !s->shift || !s->a || !s->b || !s->lb || !s->ub) {
            hpcopt_sampling_free(s);
            return NULL;
        }
    }
    for (i = 0; i < n; i++) {
        double lo = lb[i], hi = ub[i], sh = 0.0, a, b;

        s->lb[i] = lo;
        s->ub[i] = hi;
        s->kind[i]  = HPCOPT_SAMPLE_LINEAR;
        s->shift[i] = 0.0;
        s->a[i] = lo;
        s->b[i] = hi;
        if (want_log == NULL || want_log[i] == 0) continue;

        if (lo > 0.0) {
            a = log(lo);
            b = log(hi);
        } else if (lo == 0.0) {
            a = log(HPCOPT_SAMPLING_EPS);
            b = log(hi);
        } else {
            /* lb < 0, or NaN (which then fails the test below). lo + sh, not
               1.0: that is the expression of the old translated bound, and with
               PLANG's -1e24/-1e25 sentinels the 1 is lost to rounding, lo + sh is
               0, log is -inf, and the variable falls back to linear instead of
               getting a box that does not contain lb. */
            sh = 1.0 - lo;
            a = log(lo + sh);
            b = log(hi + sh);
        }
        if (isfinite(a) && isfinite(b) && a < b) {
            s->kind[i]  = HPCOPT_SAMPLE_LOG;
            s->shift[i] = sh;
            s->a[i] = a;
            s->b[i] = b;
            s->n_log++;
            if (sh != 0.0) s->n_shifted++;
        } else {
            s->kind[i] = HPCOPT_SAMPLE_FALLBACK;
            s->n_fallback++;
        }
    }
    return s;
}

void hpcopt_sampling_map(const hpcopt_sampling_space *s, double *y)
{
    int i;
    if (s == NULL || y == NULL) return;
    for (i = 0; i < s->n; i++) {
        if (s->kind[i] == HPCOPT_SAMPLE_LOG) {
            double v = exp(y[i]);
            /* No subtraction without a shift: v - 0.0 would be the same value,
               but "the same operations" is the invariance argument. */
            y[i] = (s->shift[i] != 0.0) ? v - s->shift[i] : v;
        }
    }
}

size_t hpcopt_sampling_fallback_message(const hpcopt_sampling_space *s, char *buf, size_t len)
{
    size_t used;
    int i, listed = 0;

    if (buf == NULL || len == 0) return 0;
    buf[0] = '\0';
    if (s == NULL || s->n_fallback == 0) return 0;
    used = (size_t) snprintf(buf, len,
        "WARNING: log_scale: %d variable(s) cannot be sampled in log scale (their log box is "
        "empty, inverted or not finite) and are drawn linearly in [lb, ub]:", s->n_fallback);
    for (i = 0; i < s->n && listed < 5 && used < len; i++) {
        if (s->kind[i] != HPCOPT_SAMPLE_FALLBACK) continue;
        used += (size_t) snprintf(buf + used, len - used, "%s x[%d] in [%.6g, %.6g]",
                                  listed ? "," : "", i, s->lb[i], s->ub[i]);
        listed++;
    }
    if (s->n_fallback > listed && used < len)
        snprintf(buf + used, len - used, "; and %d more", s->n_fallback - listed);
    return strlen(buf);
}

/* The setup every benchmark family calls once its dimension and box are known
 * (src/setup_benchmarks_HPC.c, benchmarks/nist/nist_bench.c). Until 2026-10 the
 * setup in this place also TRANSLATED min_dom/max_dom in place -- the coordinate
 * change every evaluation, local search and output then had to undo. Nothing
 * here touches the problem's box.
 *
 * Called again on the same experiment (the NIST suite, once per problem), it
 * replaces the previous space. The banner is printed on every call on rank 0, as
 * before; the fallback warning once per process -- the OpenMP build calls this
 * once per experiment copy, and one warning is the point. The fallback warning
 * also takes over from the old "sentinel on parameter i ... stays frozen" one: a
 * -1e24 lower bound no longer freezes its variable (nothing is translated), its
 * log box is empty, and it is drawn linearly over [lb, ub]. */
void hpcopt_setup_sampling_space(experiment_total *exp)
{
    static int warned = 0, announced = 0;
    hpcopt_sampling_space *s;
    int i, n, *want = NULL, refused;
    char msg[1024];

    if (exp == NULL) sampling_fatal("hpcopt_setup_sampling_space was handed no experiment");
    sampling_check_refresh();
    n = exp->test.bench.dim;
    /* A NON-FINITE BOUND IS REFUSED, whatever <log_scale> says. No draw can
       sample a box with an infinite or NaN end -- "linearly in [lb, ub]" would
       hand the objective -inf, +inf or NaN -- and the input parser accepts an
       infinite side in a bound, so this is where the run has to stop. */
    if (n > 0 && exp->test.bench.min_dom != NULL && exp->test.bench.max_dom != NULL) {
        const double *lo = exp->test.bench.min_dom, *hi = exp->test.bench.max_dom;
        int bad = 0, first = -1;
        for (i = 0; i < n; i++)
            if (!isfinite(lo[i]) || !isfinite(hi[i])) { if (first < 0) first = i; bad++; }
        if (bad > 0) {
            snprintf(msg, sizeof msg, "%d variable(s) have a bound that is not finite, and no point can be "
                     "drawn in such a box: first x[%d] in [%g, %g]. Give every variable a finite <lb> "
                     "and <ub>.", bad, first, lo[first], hi[first]);
            sampling_fatal(msg);
        }
    }
    /* <log_search> 1 is decided here, once, before a single point is drawn: what
       the log variant cannot run is refused (ERROR[66]/[67]), and what
       it can is recorded in the space below, where every map reads it. */
    if ((refused = hpcopt_log_search_refusal(exp, msg, sizeof msg)) != 0) log_search_refuse(refused, msg);
    if (n > 0) {
        want = (int *) malloc((size_t) n * sizeof(int));
        if (want == NULL) sampling_fatal("out of memory while building the sampling space");
        /* <log_scale> is all or nothing in the input: every variable or none. */
        for (i = 0; i < n; i++) want[i] = (exp->test._log == 1) ? 1 : 0;
    }
    s = hpcopt_sampling_build(n, exp->test.bench.min_dom, exp->test.bench.max_dom, want);
    free(want);
    if (s == NULL) sampling_fatal("the sampling space could not be built (no bounds, or no memory)");
    s->search_log = (exp->test.log_search == 1) ? 1 : 0;
    hpcopt_sampling_free(exp->test.bench.sampling);
    exp->test.bench.sampling = s;

    if (exp->execution.idp != 0) return;
    /* The banner keeps its text, which is still true: the log scale is on and a
       bound is negative. What changed is that the shift now lives in the
       generator alone. */
    if (hpcopt_sampling_any_shift(s)) printtranslationmassage();
    if (!warned && hpcopt_sampling_fallback_message(s, msg, sizeof msg) > 0) {
        warned = 1;
        fprintf(stderr, "%s\n", msg);
        fflush(stderr);
    }
    /* Which variant ran, said where a reader of the run looks first. Only the log
       variant says anything: the natural one prints what it always printed. Once
       per process, like the warning above (the OpenMP build sets up one space per
       experiment copy). */
    if (s->search_log && !announced) {
        announced = 1;
        printf("* LOG SEARCH ENABLED: <log_search> 1: %s searches the sampling space (%d variable(s) as "
               "log(x + shift), %d linearly); the objective and every output get natural x\n",
               exp->methodScatterSearch->eSSversion, s->n_log, s->n - s->n_log);
        fflush(stdout);
    }
}

static hpcopt_sampling_space *sampling_of(void *exp1_, int n, const char *who)
{
    experiment_total *exp = (experiment_total *) exp1_;
    hpcopt_sampling_space *s = (exp != NULL) ? exp->test.bench.sampling : NULL;
    char what[320];

    if (s == NULL || s->n != n) {
        snprintf(what, sizeof what, "%s: the sampling space is %s (%d variables asked, %d built); "
                 "hpcopt_setup_sampling_space must run before any point is generated",
                 who, s == NULL ? "missing" : "of another size", n, s != NULL ? s->n : -1);
        sampling_fatal(what);
    }
    return s;
}

void hpcopt_sampling_box_(void *exp1_, double *a, double *b, int *n)
{
    hpcopt_sampling_space *s = sampling_of(exp1_, *n, "hpcopt_sampling_box");
    if (*n > 0) {
        memcpy(a, s->a, (size_t) *n * sizeof(double));
        memcpy(b, s->b, (size_t) *n * sizeof(double));
    }
}

/* G, after each of the 13 generator calls. The natural variant: the draw becomes
   its natural point, by the very map and check the generators applied there until
   2026-10-20 (A's map back, natural coordinates) -- what keeps <log_search> 0
   bit-identical. The log variant: the draw is the method's point already, and stays
   as it is. */
void hpcopt_sampling_to_method_(void *exp1_, double *x, int *n)
{
    hpcopt_sampling_space *s = sampling_of(exp1_, *n, "hpcopt_sampling_to_method");
    if (s->search_log) {
        if (s_map_check)
            sampling_check_point((const experiment_total *) exp1_, s, x, s->a, s->b, draw_tol,
                                 "hpcopt_sampling_to_method (a generated point, kept in the sampling space)");
        return;
    }
    hpcopt_sampling_map(s, x);
    if (s_map_check)
        sampling_check_point((const experiment_total *) exp1_, s, x, s->lb, s->ub, map_tol,
                             "hpcopt_sampling_to_method (a generated point, mapped to natural)");
}

/* ---- the log variant's refusals ------------------------------------------- */

/* The local solvers whose wrappers evaluate through E and take the method's box:
   dhc (callfitnessfunctionfortranopenmp2_, its unit box from problem1%XL/XU),
   the two nl2sol entries (NL2SOL_pe, calcr_, calcj_ with the chain rule), misqp
   (callfitnessfunctionfortranopenmp2_ as dhc, its box and its finite-difference
   steps on problem1%XL/XU: it differentiates y -> f(E(y)) itself), the three
   derivative-free NLopt searches (fitnessfunction_nlopt_dfo, the box from
   callnlopt_'s XL/XU), the two gradient NLopt solvers (fitnessfunction_nlopt,
   with the chain rule on the gradient; the box from problem1%XL/XU), cmaes
   (callcmaes_, the box from its XL/XU), the two fides ones (fides_eval_cb: E,
   the chain rule for the gradient and for the Jacobian of the Gauss-Newton
   Hessian; callfides_ takes problem1%XL/XU) and the two fidesc ones
   (fidesc_eval_cost and fidesc_eval_full: E, and the same chain rules through
   fides_gradient_to_method and ls_gn_hessian_assemble, shared with
   fides_eval_cb; callfidesc_ takes problem1%XL/XU). Since the four branches of
   the 2026-10-21 programme, and fidesc since 2026-12-05, that is every local
   solver of the input's list
   (hpcopt_local_solvers, input_fields.h), in its order after dhc and nl2sol, so
   an input cannot reach the refusal: a name off that list is ERROR[13] in the
   parser. It refuses a solver added to the input's list whose wrapper hands the
   objective its own iterate and takes box and gradient as natural. Block 1na
   holds this list to the wrappers. */
static const char *const log_search_solvers[] = { "dhc", "nl2sol.dn2gb", "nl2sol.dn2fb", "misqp",
                                                  "nlopt.SBPLX", "nlopt.BOBYQA", "nlopt.PRAXIS",
                                                  "nlopt.LBFGS", "nlopt.VAR1", "cmaes", "fides",
                                                  "fides.gn", "fidesc", "fidesc.gn", NULL };

static int log_search_solver_ok(const char *name)
{
    int k;
    for (k = 0; log_search_solvers[k] != NULL; k++)
        if (strcmp(name, log_search_solvers[k]) == 0) return 1;
    return 0;
}

/* "a, b and c": the list above, as the refusal names it -- written from the list
   itself, so the message cannot say other solvers than the ones accepted. */
static void log_search_solver_names(char *buf, size_t len)
{
    size_t used = 0;
    int k, n;

    for (n = 0; log_search_solvers[n] != NULL; n++) ;
    if (len > 0) buf[0] = '\0';
    for (k = 0; k < n && used < len; k++)
        used += (size_t) snprintf(buf + used, len - used, "%s%s",
                                  k == 0 ? "" : (k == n - 1 ? " and " : ", "), log_search_solvers[k]);
}

/* One slot: a NULL or empty name runs nothing (an empty <solver> leaves the
   choice to the roulette, an absent <finish> to <solver>). The roulette pair is
   "a,b" as the parser stores it, so a comma splits it. */
static int log_search_slot(const char *slot, const char *names, char *why, size_t len)
{
    char one[96];
    const char *p = names;

    if (names == NULL) return 0;
    while (*p != '\0') {
        size_t k = strcspn(p, ",");
        if (k > 0) {
            snprintf(one, sizeof one, "%.*s", (int) (k < sizeof one ? k : sizeof one - 1), p);
            if (!log_search_solver_ok(one)) {
                char list[256];
                log_search_solver_names(list, sizeof list);
                snprintf(why, len, "<log_search> 1 runs the local search in the method's coordinates, which "
                         "only %s do; %s says %s", list, slot, one);
                return 67;
            }
        }
        p += k;
        if (*p == ',') p++;
    }
    return 0;
}

int hpcopt_log_search_refusal(const void *exp1_, char *why, size_t len)
{
    const experiment_total *exp = (const experiment_total *) exp1_;
    const experiment_method_ScatterSearch *m;
    const char *method;
    int code;

    if (why != NULL && len > 0) why[0] = '\0';
    if (exp == NULL || exp->test.log_search != 1) return 0;
    m = exp->methodScatterSearch;
    method = (m != NULL && m->eSSversion != NULL && m->eSSversion[0] != '\0') ? m->eSSversion : "(none)";
    if (strcmp(method, "ScatterSearch") != 0 && strcmp(method, "shade") != 0) {
        snprintf(why, len, "<log_search> 1 is for the methods ScatterSearch and shade, which search the sampling "
                 "space themselves; this input runs %s", method);
        return 66;
    }
    if (exp->test._log != 1) {
        snprintf(why, len, "<log_search> 1 needs <log_scale> 1: with <log_scale> %d the sampling space is the "
                 "natural box and nothing would be searched in log", exp->test._log);
        return 66;
    }
    /* > 0, not != 0: -1 is the parser's "default", which initintbinvars reads as 0. */
    if (exp->test.int_var > 0 || exp->test.bin_var > 0) {
        snprintf(why, len, "<log_search> 1 cannot search the integer and binary variables of this problem "
                 "(<int_var> %d, <bin_var> %d): they are rounded in the method's coordinates, and a rounded "
                 "log(x + shift) is not an integer x", exp->test.int_var, exp->test.bin_var);
        return 66;
    }
    /* No local search, no local solver: <solver> and <finish> are not read. */
    if (exp->test.local_search != 1 || m == NULL || m->loptions == NULL) return 0;
    if ((code = log_search_slot("<solver>", m->loptions->solver, why, len)) != 0) return code;
    if ((code = log_search_slot("<finish>", m->loptions->finish, why, len)) != 0) return code;
    return log_search_slot("<local_solvers>", m->loptions->local_solvers, why, len);
}

/* ERROR[66]/[67]: the headline, then the cause on a line of its own -- the shape
   of ERROR[61]'s, with a format of its own (validation/test_output_manifest.py
   renders each format of this file from the source). */
static void log_search_refuse(int code, const char *why)
{
    fprintf(stderr, "%s\n*\tlog_search: %s\n", code == 67 ? error67 : error66, why);
    fflush(stderr);
#ifdef MPI2
    {
        int up = 0;
        MPI_Initialized(&up);
        if (up) MPI_Abort(MPI_COMM_WORLD, code);
    }
#endif
    exit(code);
}
