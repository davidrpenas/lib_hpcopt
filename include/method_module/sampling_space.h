/*
 * sampling_space.h -- the box new points are drawn from.
 *
 * <log_scale> 1 asks for points spread over orders of magnitude. In the default
 * variant (<log_search> 0) that is a property of how NEW points are drawn and of
 * nothing else (internal note 2026-10-16-natural-coordinates-design):
 * every point that exists -- population, reference set,
 * archive, migration message, local search, output -- is in the problem's natural
 * coordinates, only the generators and the setup read the log box, the box
 * checker reads its copy of the natural box, and the output writers ask whether
 * anything is shifted. The log variant (<log_search> 1, below) keeps the method's
 * points in the log box instead, and the maps of this module carry them across:
 * G after the generators, E at the objective and the outputs, N for an input
 * point. Either way this module is the one place that knows the log box.
 *
 * Per variable i, from (lb_i, ub_i, log asked):
 *   not asked              LINEAR    shift 0       box [lb_i, ub_i]
 *   asked, lb_i > 0        LOG       shift 0       box [log lb_i, log ub_i]
 *   asked, lb_i == 0       LOG       shift 0       box [log eps, log ub_i]   (ess_kernel.m:527-529)
 *   asked, lb_i < 0        LOG       shift 1-lb_i  box [log(lb_i+s), log(ub_i+s)]
 *   asked, box not finite
 *   or not increasing      FALLBACK  shift 0       box [lb_i, ub_i], counted and said once on rank 0
 * A draw y in the box becomes x = exp(y) - shift (LOG) or x = y.
 *
 * TWO VARIANTS, ONE SPACE (internal note 2026-10-20-log-search-design). With <log_search>
 * 0 -- the default, and all the above -- the method searches natural coordinates:
 * the generators' map G turns each draw into its natural point and the evaluation
 * map E is the identity. With <log_search> 1 (ScatterSearch and shade only) the
 * method searches the sampling space itself: G is the identity, y stays y, and E
 * turns a method point into the natural one where it reaches the objective or an
 * output. The setup records the variant here (search_log); every map below asks
 * it, and nothing downstream guesses it.
 *
 * PLANG v3.0.1+'s -1e24/-1e25 lower bounds take the FALLBACK row: the shift
 * 1 - lb loses its 1 to rounding, lb + s is 0 and the log box has no lower end.
 * Those are natural-log parameters, and linear draws over [lb, ub] give exp(x) = 0
 * for practically every point -- what 8a72c22 evaluated in practice too
 * (coordinator's decision of 2026-10-18, after measuring the reference).
 *
 * No include of configuration.h, here or in sampling_space.c: it defines a
 * macro named `e`.
 */
#ifndef HPCOPT_SAMPLING_SPACE_H
#define HPCOPT_SAMPLING_SPACE_H

#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <def_errors.h>

#ifdef __cplusplus
extern "C" {
#endif

/* MATLAB's eps, == DBL_EPSILON. It replaces the 1e-6 the old log converters
   put in place of a zero bound, which inverted the box of every variable with
   lb == 0 and ub < 1e-6 (B3's ten [0, 1e-7], PLANG 3.0.0's one, PLANG 4.0.0's
   seven). */
#define HPCOPT_SAMPLING_EPS 2.220446049250313e-16

#define HPCOPT_SAMPLE_LINEAR   0
#define HPCOPT_SAMPLE_LOG      1
#define HPCOPT_SAMPLE_FALLBACK 2

typedef struct hpcopt_sampling_space {
    int     n;
    int    *kind;        /* HPCOPT_SAMPLE_*                                      */
    double *shift;       /* s_i: 1 - lb_i for a LOG variable with lb_i < 0, else 0 */
    double *a, *b;       /* the box the generators draw in                       */
    double *lb, *ub;     /* the natural box, as the input declared it            */
    int     n_log;       /* variables drawn in log                               */
    int     n_shifted;   /* LOG variables with a shift                           */
    int     n_fallback;  /* asked for in log, drawn linearly                     */
    int     search_log;  /* 1: the method searches this space (<log_search> 1)    */
} hpcopt_sampling_space;

/* want_log NULL means no variable in log. NULL on bad arguments or no memory. */
hpcopt_sampling_space *hpcopt_sampling_build(int n, const double *lb, const double *ub,
                                             const int *want_log);
void   hpcopt_sampling_free(hpcopt_sampling_space *s);
/* y (n values in the box) becomes the natural point, in place. */
void   hpcopt_sampling_map(const hpcopt_sampling_space *s, double *y);
/* The one-line warning for the fallback variables, naming each with its box;
   returns its length, 0 (and an empty buf) when there is nothing to say. */
size_t hpcopt_sampling_fallback_message(const hpcopt_sampling_space *s, char *buf, size_t len);

/* The `translation` attribute of results.h5/results.json: 1 when some variable
   is shifted for sampling. Header-only, so the output writers need no new
   object to link. */
static inline int hpcopt_sampling_any_shift(const hpcopt_sampling_space *s)
{
    return (s != NULL && s->n_shifted > 0) ? 1 : 0;
}

/* ---- the method's coordinates -------------------------------------------
 * Static inline, as hpcopt_sampling_any_shift above, and for the same reason:
 * the output layer and evaluationinterface.c are compiled on their own by tests
 * and replayers that do not link sampling_space.c (blocks 1d, 1v, 1y, 1or). No
 * identifier `e` anywhere below: configuration.h, included before this header by
 * evaluationinterface.c, defines it as a macro. A NULL space is the natural
 * variant. */

/* 1 when the method searches the sampling space (<log_search> 1). */
static inline int hpcopt_sampling_search_log(const hpcopt_sampling_space *s)
{
    return (s != NULL && s->search_log) ? 1 : 0;
}

/* The method's box. *lo and *hi come in pointing at the natural box -- the arrays
   the caller has always read -- and are redirected to the sampling box only in
   the log variant, so the natural variant reads the very same memory as before. */
static inline void hpcopt_sampling_method_box(const hpcopt_sampling_space *s,
                                              const double **lo, const double **hi)
{
    if (hpcopt_sampling_search_log(s)) { *lo = s->a; *hi = s->b; }
}

/* E: a point of the method -> the natural point the objective and the outputs
   get. The identity in the natural variant (a copy when x is not y). In the log
   variant, per LOG variable, exp(y) - shift -- hpcopt_sampling_map's expression,
   in its order, so E of a draw is bit for bit the natural point G hands the
   natural variant -- then put on [lb, ub]: a y on its box edge maps up to ~27 ulps
   outside the box (test_sampling_space.c, edge_tol), which the natural variant's
   evaluation correction puts back and nothing would here. The
   comparisons leave a NaN a NaN. LINEAR and FALLBACK variables are y itself. */
static inline void hpcopt_sampling_method_to_natural(const hpcopt_sampling_space *s,
                                                     const double *y, double *x)
{
    int i;
    if (s == NULL) return;
    for (i = 0; i < s->n; i++) {
        double v = y[i];
        if (s->search_log && s->kind[i] == HPCOPT_SAMPLE_LOG) {
            v = exp(v);
            if (s->shift[i] != 0.0) v = v - s->shift[i];
            if (v < s->lb[i]) v = s->lb[i];
            else if (v > s->ub[i]) v = s->ub[i];
        }
        x[i] = v;
    }
}

/* N: a natural point -> the method's coordinates, for a point that enters the
   method from outside it (the input's <point>s, loadinitpoints_). The identity in
   the natural variant. In the log variant, per LOG variable: on [lb, ub] first --
   what the natural variant's evaluation does to an outside point under the clamp
   rule, and what keeps log's argument positive -- then log(x + shift), then on
   [a, b]: x = 0 on lb == 0 is log 0 = -inf and lands on a = log eps. */
static inline void hpcopt_sampling_natural_to_method(const hpcopt_sampling_space *s,
                                                     const double *x, double *y)
{
    int i;
    if (s == NULL) return;
    for (i = 0; i < s->n; i++) {
        double v = x[i];
        if (s->search_log && s->kind[i] == HPCOPT_SAMPLE_LOG) {
            if (v < s->lb[i]) v = s->lb[i];
            else if (v > s->ub[i]) v = s->ub[i];
            v = log((s->shift[i] != 0.0) ? v + s->shift[i] : v);
            if (v < s->a[i]) v = s->a[i];
            else if (v > s->b[i]) v = s->b[i];
        }
        y[i] = v;
    }
}

/* dx_i/dy_i of E at y: exp(y) (= x + shift) for a LOG variable in the log
   variant, 1 otherwise -- the derivative of the smooth map, also where E clamps,
   a rounding-sized region. */
static inline double hpcopt_sampling_dxdy(const hpcopt_sampling_space *s, int i, double y)
{
    return (hpcopt_sampling_search_log(s) && s->kind[i] == HPCOPT_SAMPLE_LOG) ? exp(y) : 1.0;
}

/* The chain rule for a Jacobian the benchmark took with respect to x, column-major
   m x n -- J[r + j*m], r a residual, j a parameter: calcj_'s layout. Column j is
   multiplied by dx_j/dy_j. Nothing at all happens in the natural variant. */
static inline void hpcopt_sampling_jacobian_to_method(const hpcopt_sampling_space *s,
                                                      const double *y, double *J, int m)
{
    int j, r;
    if (!hpcopt_sampling_search_log(s) || J == NULL || y == NULL || m <= 0) return;
    for (j = 0; j < s->n; j++) {
        double d;
        if (s->kind[j] != HPCOPT_SAMPLE_LOG) continue;
        d = exp(y[j]);
        for (r = 0; r < m; r++) J[r + (size_t) j * (size_t) m] *= d;
    }
}

/* E at the output boundary (savehdf5point_, updateresultsess_): the natural copy of
   a method point for the writers, or -- in the natural variant -- the point
   itself, the same pointer, nothing copied. The no-point sentinel initbestvars
   leaves in xbest (DBL_MAX in every coordinate) is not a point and passes through,
   coordinate by coordinate, as does anything non-finite. The copy lives
   in one buffer per translation unit and holds until that unit's next call: every
   caller copies it out before it returns, and none runs inside an OpenMP region. */
static inline double *hpcopt_sampling_output_point(const hpcopt_sampling_space *s, double *x, int n)
{
    static double *buf = NULL;
    static int cap = 0;
    int i;

    if (!hpcopt_sampling_search_log(s) || x == NULL || n <= 0) return x;
    if (n != s->n) {
        /* ERROR[61], the code of every other size mismatch of the sampling space
           (sampling_of in sampling_space.c), with its detail line. Spelled out
           here because this map is inline in the output layer, whose replay
           builds link no sampling_space.c; the log variant it serves runs on one
           rank, so exit() ends the run. */
        fprintf(stderr, "%s\n*\thpcopt_sampling_output_point: the sampling space is of another size "
                "(%d variables asked, %d built); hpcopt_setup_sampling_space must run before any "
                "point is generated\n", error61, n, s->n);
        fflush(stderr);
        exit(61);
    }
    if (n > cap) {
        double *nb = (double *) realloc(buf, (size_t) n * sizeof(double));
        if (nb == NULL) {
            fprintf(stderr, "ERROR: out of memory mapping a point to natural coordinates for the output.\n");
            exit(1);
        }
        buf = nb;
        cap = n;
    }
    hpcopt_sampling_method_to_natural(s, x, buf);
    for (i = 0; i < n; i++)
        if (!(fabs(x[i]) < DBL_MAX)) buf[i] = x[i];
    return buf;
}

/* Fortran (implicit interface: trailing underscore, everything by reference;
   exp1 is the experiment_total the Fortran side carries as TYPE(C_PTR)). Each
   ends the run with ERROR[61] if the space is missing or of another size (the setup
   ends it with ERROR[61] too when a bound is not finite).
   hpcopt_sampling_to_method_ is G, after each of the 13 generator calls: A's map
   to the natural point in the natural variant, the identity in the log variant.
   With HPCOPT_CHECK_BOX=1 it also ends the run with ERROR[60] when the point it
   hands back lies outside the method's box -- [lb, ub] beyond the map's own
   rounding, or [a, b] beyond the rounding of a + r (b - a). */
void hpcopt_sampling_box_(void *exp1, double *a, double *b, int *n);
void hpcopt_sampling_to_method_(void *exp1, double *x, int *n);

/* The refusals of the log variant, without exiting: 0, or 66/67 with
   the cause in why. hpcopt_setup_sampling_space prints and exits with it. The
   argument is an experiment_total. */
int hpcopt_log_search_refusal(const void *exp1, char *why, size_t len);

#ifdef __cplusplus
}
#endif

#endif /* HPCOPT_SAMPLING_SPACE_H */
