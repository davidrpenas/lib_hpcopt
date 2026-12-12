#ifndef FIDES_WRAP_H
#define FIDES_WRAP_H

/*
 * Bridge between lib_hpcopt (C/Fortran) and fides-cpp (C++).
 *
 * The interface is DELIBERATELY FLAT: not a single project type crosses to the
 * C++ side. Pulling structure_paralleltestbed.h into a C++ translation unit
 * would require that whole header tree to be C++-clean, and it is not. This way
 * the only C++ code in the binary is this wrapper, which knows only doubles.
 *
 * fides is an interior reflective trust region (Coleman-Li): it respects the
 * bounds by construction and needs a gradient. The Hessian can come from outside
 * (Gauss-Newton, 2*J^T J) or be approximated by fides itself with BFGS.
 */

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Evaluates at x. Writes f; writes g (n slots) unless g is NULL, and H (n*n,
 * row-major) only if H != NULL, which happens only in Gauss-Newton mode.
 *
 * g == NULL ASKS FOR THE COST ALONE. The wrapper asks for it first at every trial
 * point and for the derivatives only where fides can take the step -- a cost
 * below the current one -- the way NL2SOL asks for R before J: on AMIGO the cost
 * with its sensitivities can cost four orders of magnitude more than the cost
 * alone where the model is hardest to integrate. A cost that is not below the
 * current one is a rejected step, whatever fides predicted: its subproblem can
 * predict an increase, and its ratio then accepts one. And it returns the best
 * point it evaluated, which a trial point whose derivatives could not be had
 * can be.
 *
 * THREE ANSWERS, told apart by the value:
 *   - an evaluation: f finite and below DBL_MAX, g (and H) finite;
 *   - a point that cannot be evaluated: f NaN or infinite, or a derivative that
 *     is not finite. The wrapper hands fides a REJECTED STEP (an infinite value,
 *     a NaN gradient), so the trust region shrinks and the search goes on; at the
 *     start point there is nothing to go on from, and the search ends there
 *     (-6). Do NOT return a zero gradient with a finite value: that is a
 *     stationary point to fides;
 *   - the caller's STOP: f == DBL_MAX exactly, with g (and H) zero -- what
 *     callfides_' callback answers when the run-time guard refuses the
 *     evaluation. fides ends on that iteration, at its best point.
 * Until 2026-10-21 a point that could not be evaluated was DBL_MAX with a zero
 * gradient too, and fides read the zero gradient as convergence: the search
 * ended there with gtol ("gradient norm 0.00E+00 < 1.00E-06").
 */
typedef void (*fides_eval_fn)(const double *x, double *f, double *g, double *H,
                              void *ctx);

/*
 * Minimises. Returns fides' ExitStatus verbatim, plus this wrapper's own codes:
 *    1 ftol   2 xtol   3 gtol            (convergence)
 *    0 did_not_run  -1 max_iter  -2 max_time  -3 not_finite
 *   -4 exceeded_boundary  -5 delta_too_small
 *   -6 point_not_evaluable (wrapper-specific: the start point could not be
 *      evaluated -- the search does not run, x is returned as it came and
 *      *fval is DBL_MAX -- or the best value is not finite)
 *   -100 exception inside fides (wrapper-specific code)
 *
 * There is one further code that fidescpp_minimize never returns: -7
 * budget_exhausted, added by callfides_ when the global time/evaluation guard
 * is what cut the search. See fides_final_status in localsolvers.c.
 *
 *   n           dimension
 *   x           in: initial point; out: best point
 *   fval        out: value at x
 *   lb, ub      bounds (n slots each); NULL = unbounded
 *   use_gn      1 = exact Gauss-Newton Hessian (H is requested at every
 *                   evaluation)
 *               0 = fides approximates it with BFGS and H is never requested
 *   maxiter     iteration limit
 *   maxtime_s   time limit in seconds; <1 s is floored to 1 s; >=1e8 = no limit
 *   nevals_out  out: callbacks made -- an evaluation each, unless the caller's
 *               callback refused it (callfides_ counts the evaluations itself)
 *   niter_out   out: iterations performed (the analogue of NL2SOL's niter:
 *               tells "made no progress" apart from "converged")
 */
/* The fidescpp_ prefix: fidesc (src/fidesc), compiled into the same binary,
 * defines its own fides_minimize, and two definitions of one name in the
 * objects of one link are a duplicate symbol. These two functions were
 * fides_minimize and fides_status_str until 2026-12. */
int fidescpp_minimize(int n, double *x, double *fval,
                      const double *lb, const double *ub,
                      fides_eval_fn eval, void *ctx,
                      int use_gn, int maxiter, double maxtime_s,
                      long *nevals_out, int *niter_out);

/* Text for the code returned by fidescpp_minimize, for the logs. */
const char *fidescpp_status_str(int code);

#ifdef __cplusplus
}
#endif

#endif
