/* fidesc bounds and affine scaling (P1a Task 5): literal translations of the fides
 * 0.8.2 (d6bb20b) Optimizer methods that work on lb/ub.
 *
 *   fx_bounds_check         Optimizer.__init__ bound checks   minimize.py:307-314
 *   fx_degeneracy_margins   Optimizer.degeneracy_margins      minimize.py:948-972
 *   fx_project_into_bounds  Optimizer.project_into_bounds     minimize.py:974-994
 *   fx_active_at_margin     Optimizer.active_at_margin        minimize.py:996-1018
 *   fx_make_non_degenerate  Optimizer.make_non_degenerate     minimize.py:1020-1025
 *   fx_get_affine_scaling   Optimizer.get_affine_scaling      minimize.py:1027-1061
 *   fx_check_in_bounds      Optimizer.check_in_bounds         minimize.py:1248-1277
 *
 * Optimizer.make_non_degenerate (minimize.py:1020-1025), which no fides module calls
 * (Appendix C item 18; pinned by test_c_bounds.py), is translated all the same as
 * fx_make_non_degenerate at the end of this file (P1d Task 13, P1d-15): fides'
 * tests/test_steps.py:508 calls it.
 *
 * Every numpy array expression becomes one loop over i with each operation in its own
 * rounding and the operand order of the Python source. No expression of these methods
 * reads another index than its own, so the loops equal the array expressions. Where
 * fides recomputes degeneracy_margins() inside a method (:991, :1011), the caller
 * passes the margins computed once by fx_degeneracy_margins: the computation is a pure
 * function of lb and ub, so the bits are the same. */
#include <math.h>

#include "fidesc.h"
#include "fidesc_internal.h"
#include "pyops.h"

int fx_bounds_check(int n, const double *lb, const double *ub)
{
    int i;

    /* :307-308 np.isnan(self.lb).any() or np.isnan(self.ub).any() -> ValueError
     * (any NaN, whatever its sign or payload, signalling NaNs included) */
    for (i = 0; i < n; i++)
        if (isnan(lb[i]) || isnan(ub[i]))
            return FIDES_ERR_VALUE;
    /* :309-314 (self.lb > self.ub).any() -> ValueError. IEEE compare: lb = +0.0 with
     * ub = -0.0 passes, as in numpy; lb == ub (fixed variable) and lb == ub == +-inf
     * pass. */
    for (i = 0; i < n; i++)
        if (lb[i] > ub[i])
            return FIDES_ERR_VALUE;
    return FIDES_OK;
}

/* One entry of :961-965:
 *     margin = np.zeros(bound.shape)
 *     finite = np.isfinite(bound)
 *     margin[finite] = 1e2 * np.spacing(np.maximum(1.0, np.abs(bound[finite])))
 * - a non-finite bound keeps the +0.0 of np.zeros;
 * - np.maximum(1.0, |b|): the Python float is the first operand; on the tie |b| == 1.0
 *   numpy returns the second operand (p0-facts corr. 5), the same bits; |b| is never
 *   NaN here (fx_bounds_check);
 * - np.spacing, then the product 1e2 * spacing in that order (Appendix C item 16, :963);
 * - H17: |b| = DBL_MAX gives spacing(DBL_MAX) = inf, so the margin is inf. */
static double bound_margin(double b)
{
    if (!isfinite(b))
        return 0.0;
    return 1e2 * fx_np_spacing(fx_np_maximum(1.0, fabs(b)));
}

void fx_degeneracy_margins(int n, const double *lb, const double *ub, double *mlb,
                           double *mub)
{
    int i;

    /* :959-967 for bound in (self.lb, self.ub): the lb margins, then the ub margins */
    for (i = 0; i < n; i++)
        mlb[i] = bound_margin(lb[i]);
    for (i = 0; i < n; i++)
        mub[i] = bound_margin(ub[i]);
    for (i = 0; i < n; i++) {
        /* :968 width = self.ub - self.lb. H17: lb == ub == +-inf gives inf - inf = NaN;
         * -DBL_MAX .. DBL_MAX overflows to inf; lb = +0.0, ub = -0.0 gives -0.0. */
        double width = ub[i] - lb[i];

        /* :969 narrow = mlb + mub > width: a NaN width is never narrow; lb == ub gives
         * width 0, always narrow (the margins are >= 2e-14 or inf). */
        if (mlb[i] + mub[i] > width) {
            /* :970-971 mlb[narrow] = width[narrow] / 2, the same for mub: a true
             * division (Appendix C item 16), -0.0 / 2 stays -0.0. The mask was taken
             * before either assignment, as in numpy. */
            mlb[i] = width / 2.0;
            mub[i] = width / 2.0;
        }
    }
}

int fx_check_in_bounds(int n, const double *lb, const double *ub, const double *x,
                       int *exitflag)
{
    int i;
    double diff;

    /* :1264-1277 zip([self.ub, self.lb], [-1.0, 1.0], ...): the upper bounds first.
     * Python raises the same RuntimeError class with exitflag EXCEEDED_BOUNDARY for
     * either bound; only the message differs, which the trace does not record. */
    for (i = 0; i < n; i++) {
        /* :1270 diff = sign * (ref - x), sign = -1.0. H16: x = ub = +-inf gives
         * inf - inf = NaN. GCC may fold -1.0 * d into -d, which flips the sign bit of
         * a NaN that mulsd would keep; diff is only compared, never stored. */
        diff = -1.0 * (ub[i] - x[i]);
        /* :1271 `not np.all(diff <= 0)`: NaN (from a NaN x or H16) is a violation */
        if (!(diff <= 0.0))
            goto exceeded;
    }
    for (i = 0; i < n; i++) {
        diff = 1.0 * (lb[i] - x[i]);    /* :1270, sign = 1.0: x = lb = -inf gives NaN */
        if (!(diff <= 0.0))
            goto exceeded;
    }
    return FIDES_OK;

exceeded:
    *exitflag = FIDES_EXIT_EXCEEDED_BOUNDARY;   /* :1273 */
    return FIDES_ERR_RUNTIME;                   /* :1274 raise RuntimeError */
}

int fx_project_into_bounds(int n, const double *lb, const double *ub, const double *mlb,
                           const double *mub, const double *x, double *xp, int *exitflag)
{
    int i, outside = 0;

    /* :992 np.any(x < self.lb - mlb) or np.any(x > self.ub + mub): each bound sum in its
     * own rounding (lb - mlb, ub + mub); a NaN x compares false and is not checked here;
     * x = ub = +inf is not outside (inf > inf + 0.0 is false). */
    for (i = 0; i < n && !outside; i++)
        outside = x[i] < lb[i] - mlb[i];
    for (i = 0; i < n && !outside; i++)
        outside = x[i] > ub[i] + mub[i];
    if (outside) {
        /* :993 self.check_in_bounds(x): raises, or returns and the projection runs */
        int status = fx_check_in_bounds(n, lb, ub, x, exitflag);

        if (status != FIDES_OK)
            return status;              /* xp untouched, as Python returns nothing */
    }
    /* :994 np.minimum(np.maximum(x, self.lb + mlb), self.ub - mub):
     * - x is the first operand of np.maximum, lb + mlb the second; the result is the
     *   first operand of np.minimum, ub - mub the second. A +-0 tie returns the second
     *   operand (p0-facts corr. 5): lb = ub = -0.0 maps x = +0.0 to -0.0.
     * - A NaN x is the first operand of both and propagates with its payload.
     * - Elementwise, all of x[i] is read before xp[i] is written: xp may alias x. */
    for (i = 0; i < n; i++)
        xp[i] = fx_np_minimum(fx_np_maximum(x[i], lb[i] + mlb[i]), ub[i] - mub[i]);
    return FIDES_OK;
}

void fx_active_at_margin(int n, const double *lb, const double *ub, const double *mlb,
                         const double *mub, const double *x, const double *grad,
                         int *active)
{
    int i;

    for (i = 0; i < n; i++) {
        /* :1012-1013 bounds = self.lb.copy(); bounds[grad < 0] = self.ub[grad < 0]
         * :1014-1015 margin = mlb.copy();     margin[grad < 0] = mub[grad < 0]
         * grad = -0.0 and a NaN grad are not < 0: they take lb and mlb. */
        double bound = (grad[i] < 0.0) ? ub[i] : lb[i];
        double margin = (grad[i] < 0.0) ? mub[i] : mlb[i];

        /* :1018 np.isfinite(bounds) & (np.abs(x - bounds) <= 2 * margin): 2 * margin is
         * 2.0 * margin in its own rounding (inf for the H17 margin); a NaN x fails <=. */
        active[i] = isfinite(bound) && (fabs(x[i] - bound) <= 2.0 * margin);
    }
}

void fx_get_affine_scaling(int n, const double *lb, const double *ub, const double *x,
                           const double *grad, double *v, double *dv)
{
    int i;

    for (i = 0; i < n; i++) {
        double bound;

        /* :1050 v = np.sign(grad) + (grad == 0), through the Task 2 helper: the bool
         * array is cast to 0.0 / 1.0 and added in float64. np.sign maps +-0 to +0.0
         * (+ 1.0 gives 1.0) and passes a NaN through; NaN + 0.0 keeps the payload (a
         * signalling NaN comes out quiet, in numpy's add as in the helper). Appendix T
         * §3.5's `g==0?1:NAN` form is not bitwise (it writes a canonical +NaN). */
        v[i] = fx_np_sign_plus_eq0(grad[i]);
        dv[i] = 0.0;                                       /* :1051 np.zeros */
        /* :1056-1057 bounds = self.lb.copy(); bounds[grad < 0] = self.ub[grad < 0]:
         * -0.0 and NaN take lb */
        bound = (grad[i] < 0.0) ? ub[i] : lb[i];
        /* :1058-1060 bounded = np.isfinite(bounds); v[bounded] = x - bounds; dv = 1 */
        if (isfinite(bound)) {
            v[i] = x[i] - bound;
            dv[i] = 1.0;
        }
    }
}

/* ---- P1d Task 13: Optimizer.make_non_degenerate (minimize.py:1020-1025; P1d-15) ------------ */

int fx_make_non_degenerate(fides_optimizer *opt)
{
    /* :1025 self.x = self.project_into_bounds(self.x), with the margins fides_create computed
     * once (fx_degeneracy_margins is a pure function of lb and ub, so they are the bits of
     * the recomputation at :991). xp aliases x, which fx_project_into_bounds allows. On its
     * raise (check_in_bounds, :993: RuntimeError, exitflag EXCEEDED_BOUNDARY) x is left as
     * it was, as fides assigns nothing then. */
    return fx_project_into_bounds(opt->n, opt->lb, opt->ub, opt->mlb, opt->mub, opt->x,
                                  opt->x, &opt->exitflag);
}
