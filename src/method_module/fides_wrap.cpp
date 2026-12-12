/*
 * fides-cpp wrapper. The only C++ translation unit in the CORE binary.
 * See fides_wrap.hpp for why the interface is flat.
 */
#include "fides_wrap.hpp"

#include <fides/constants.hpp>
#include <fides/hessian_approximation.hpp>
#include <fides/minimize.hpp>

#include <blaze/math/DynamicMatrix.h>
#include <blaze/math/DynamicVector.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <memory>
#include <vector>

/* Wrapper-specific code, outside the range of fides::ExitStatus (1..3, 0,
 * -1..-5) and of the -100 exception code: the start point, or the "optimum"
 * fides returns, is a non-evaluable point. */
#define FIDES_NO_EVALUABLE (-6)

namespace {
/* Thrown by the cost function at the START point when it cannot be evaluated
 * (or the caller stopped): fides cannot begin from a value that is not one --
 * Optimizer::minimize checks the first value outside its own try and throws on
 * a non-finite one -- and the old sanitised DBL_MAX with a zero gradient made it
 * take a zero step, evaluate the same point again and stop on ftol: two
 * evaluations of a point already known to be useless. */
struct start_not_evaluable {};
}

extern "C" int
fidescpp_minimize(int n, double *x, double *fval,
                  const double *lb, const double *ub,
                  fides_eval_fn eval, void *ctx,
                  int use_gn, int maxiter, double maxtime_s,
                  long *nevals_out, int *niter_out)
{
    if (n <= 0 || x == nullptr || eval == nullptr) return -100;

    long nevals = 0;

    /* THE BOX. fides makes a trial point as x + s + s0, and that can land a
     * rounding outside the box: 2 of 12153 callbacks over the 600 quadratics of
     * validation/test_fides_wrap.cpp, and on VEP P1 in the log variant an iterate
     * 1 ulp above its bound log 2 ended the run with ERROR[60] under
     * HPCOPT_CHECK_BOX=1. The point the callback evaluates is put back on
     * [lb, ub] (as RUN_MISQP does with MISQP's iterate), and what the search
     * returns is a point the callback evaluated (best_x below), so in [lb, ub]
     * too. fides itself keeps the box as it is: widened by a margin it walks into
     * the margin and overshoots that by a rounding instead (27 of the 600 ended
     * as exceeded_boundary, against 1 without). */
    blaze::DynamicVector<double> vlb(n), vub(n), x0(n);
    std::vector<double> clo(n), chi(n);
    for (int i = 0; i < n; ++i) {
        clo[i] = vlb[i] = lb ? lb[i] : -std::numeric_limits<double>::infinity();
        chi[i] = vub[i] = ub ? ub[i] :  std::numeric_limits<double>::infinity();
        x0[i]  = x[i];
    }

    fides::Options opts;
    opts.maxiter = (maxiter > 0) ? maxiter : 1000;
    /* CONVERGENCE RELATIVE TO THE COST, NOT ABSOLUTE. fides' defaults stop on
     * |f - f_prev| < fatol + frtol |f_prev| with fatol = 1e-8, and on ||g|| <=
     * gatol = 1e-6, both absolute: pyfides' choice for likelihoods of order
     * 1e2-1e4, where the relative term decides anyway. This library's costs go
     * from 1e-25 (NIST lanczos1, a zero-residual problem) to 1e6 (BioPreDyn
     * B6), and a VEP cost is ||R||, which is 0 at the parameters that made the
     * data. Below a cost of one the absolute terms decide, and they decide early:
     * from NIST's own start points fides stopped on ftol at an SSR of 1e-6 on
     * lanczos1-3 (certified 1.4e-25, 2.2e-11, 1.6e-8), at 1e-5 to 0.3 relative
     * error on bennett5, mgh09, mgh17 and roszman1, where
     * nl2sol, whose absolute test is on the cost itself (AFCTOL ~ 1e-20), reaches
     * all of them. With both absolute terms at zero the tests are frtol = 1e-8
     * on the relative change of the cost, and a gradient that is exactly zero --
     * which is also how the caller's stop still ends a search at once (its zero
     * gradient, fides_wrap.hpp). On costs above one frtol |f| was already the
     * larger term; a search that ended on a gradient below 1e-6 now ends on the
     * next relative change of the cost below 1e-8. */
    /* fatol is DBL_MIN, not 0: with an absolute term of exactly 0 the test
     * |f - f_prev| < frtol |f_prev| can never pass when f_prev is 0, so a cost
     * of exactly 0 -- a VEP ||R|| at the parameters that made the data, where
     * ||R|| is not differentiable and its gradient need not vanish -- rejected
     * step after step until the radius was too small (27 callbacks in
     * test_fides_wrap.cpp's case_zero_cost). DBL_MIN makes 0 against 0 an ftol
     * stop and changes nothing else: once frtol |f_prev| >= 2^-968, i.e. for
     * |f_prev| above ~3e-284, DBL_MIN = 2^-1022 is below half an ulp of it and
     * the sum rounds to frtol |f_prev| exactly. */
    opts.fatol = std::numeric_limits<double>::min();
    opts.gatol = 0.0;
    /* maxtime is std::chrono::seconds while the limit arrives in fractional
     * seconds, so there were two edges that left fides WITHOUT a limit exactly
     * when it is most needed: maxtime_s == 0 (global budget already exhausted)
     * did not enter the if, and any value below 1 s truncated to 0 s. In both
     * cases the local search started uncapped right against the queue wall.
     * One second is used as the minimum whenever there is a limit; what really
     * cuts in that regime is the per-evaluation guard in fides_eval_cb. */
    if (maxtime_s < 1.0e8) {
        long long seconds = static_cast<long long>(maxtime_s);
        if (seconds < 1) seconds = 1;
        opts.maxtime = std::chrono::seconds(seconds);
    }

    /* In Gauss-Newton mode the Hessian is supplied by the problem (2*J^T J) and
     * fides must not update it: hessian_approximation = nullptr. In the other
     * mode the gradient is enough and fides keeps its own BFGS. */
    std::unique_ptr<fides::BFGS> bfgs;
    fides::HessianApproximation *happrox = nullptr;
    if (!use_gn) {
        bfgs = std::make_unique<fides::BFGS>();
        happrox = bfgs.get();
    }

    const bool want_h = (use_gn != 0);
    const double DMAX = std::numeric_limits<double>::max();
    const double NaN  = std::numeric_limits<double>::quiet_NaN();
    const double INF  = std::numeric_limits<double>::infinity();

    /* The optimizer, once it exists: the cost function reads its current value
       and derivatives (public members) to tell which trial points need theirs. */
    const fides::Optimizer *optp = nullptr;

    /* THE BEST POINT THE SEARCH EVALUATED, which is what it returns. fides
       returns its current iterate, and a trial point whose cost came in below it
       but whose derivatives could not be had -- the run-time guard stopped the
       search between the two, or the sensitivities failed where the cost did not
       -- is a better point fides never took. */
    double best_f = INF;
    blaze::DynamicVector<double> best_x(n);

    /* A rejected trial point passed fides' ftol test (see the cost function). */
    bool ftol_on_rejection = false;

    fides::cost_function_t fun =
        [&](blaze::DynamicVector<double> p) -> fides::cost_fun_ret_t {
            std::vector<double> px(n), g(n, 0.0), H;
            /* the point evaluated: fides' point on [lb, ub] (see clo/chi) */
            for (int i = 0; i < n; ++i) px[i] = std::min(std::max(p[i], clo[i]), chi[i]);
            const bool first = (nevals == 0);
            blaze::DynamicVector<double> vg(n);
            blaze::DynamicMatrix<double> vH;
            if (want_h) vH.resize(n, n);

            /* THE COST FIRST AT A TRIAL POINT, THE DERIVATIVES ONLY WHERE THE STEP
             * CAN BE TAKEN. fides reads a trial point's derivatives only when it
             * accepts the step (Optimizer::update: the BFGS update, the next
             * gradient and Hessian), and with the predicted change qpval_ < 0 it
             * accepts only a cost below the current one -- the trust-region ratio
             * (f + qpval - fval_) / qpval_ is positive only for f < fval_ - qpval,
             * qpval >= 0 -- so a point that cannot be evaluated, or whose cost is
             * not below fval_, is a rejected step decided by its cost alone, the
             * way NL2SOL asks for R at a trial point and for J only at an accepted
             * one. It goes to fides as a point that cannot be evaluated (below):
             * Optimizer::update_tr_radius then shrinks the radius by the very
             * formula it uses for a ratio <= mu. And not with the current point's
             * derivatives, which is what this first did: fides' subproblem can
             * return a step whose predicted change is itself an increase
             * (qpval_ > 0: with a Hessian that is not positive definite, which
             * BFGS becomes in rounding on PLANG 3.1.0), the ratio then accepts a
             * cost INCREASE, and the BFGS update took y = g - g = 0 and filled
             * the Hessian with NaN -- not_finite in all 4 BFGS runs on PLANG
             * 3.1.0 (one of them: "fval diff +5.49E-01 | pred diff +9.88E-01 |
             * accept 1"); in Gauss-Newton mode the same acceptance went on in
             * silence from a point whose gradient and Hessian were another's.
             * A cost that is not below the current one is never a step. On
             * AMIGO the cost with its sensitivities can cost four orders of
             * magnitude more than the cost alone where the model is hardest to
             * integrate (B2, seed 1: 0.10 s against 1208 s, both failed), so this
             * is what bounds a search to one ordinary evaluation past its time. */
            if (!first && optp != nullptr) {
                double fc = 0.0;
                eval(px.data(), &fc, nullptr, nullptr, ctx);
                ++nevals;
                if (fc == DMAX) {                  /* the caller's stop: see below */
                    vg = 0.0;
                    if (want_h) vH = 0.0;
                    return std::make_tuple(INF, vg, vH);
                }
                if (std::isfinite(fc) && fc < best_f) {
                    best_f = fc;
                    for (int i = 0; i < n; ++i) best_x[i] = px[i];
                }
                if (!(fc < optp->fval_)) {         /* not evaluable, or not below: a rejected step */
                    if (want_h) vH = 0.0;
                    /* fides' own ftol test on this rejected step, which the answer
                     * below would hide from it: Optimizer::check_convergence stops
                     * when delta_ <= delta_iter_ -- always so once a step is
                     * rejected -- and |f - fval_| < fatol + frtol |fval_|. Such a
                     * search ends here as fides would have ended it, on the zero
                     * gradient of the stop (and is reported as ftol, below). */
                    if (std::isfinite(fc) &&
                        std::fabs(fc - optp->fval_) < opts.fatol + opts.frtol * std::fabs(optp->fval_)) {
                        ftol_on_rejection = true;
                        vg = 0.0;
                        return std::make_tuple(INF, vg, vH);
                    }
                    vg = NaN;
                    return std::make_tuple(INF, vg, vH);
                }
            }

            if (want_h) H.assign(static_cast<size_t>(n) * n, 0.0);
            double f = 0.0;
            eval(px.data(), &f, g.data(), want_h ? H.data() : nullptr, ctx);
            ++nevals;

            /* A non-finite gradient is NOT a gradient (same criterion as 053b5fa
             * for the Jacobian), and neither is a non-finite Hessian. */
            bool derivatives_ok = true;
            for (int i = 0; i < n && derivatives_ok; ++i)
                if (!std::isfinite(g[i])) derivatives_ok = false;
            if (want_h) {
                const size_t nn = static_cast<size_t>(n) * n;
                for (size_t k = 0; k < nn && derivatives_ok; ++k)
                    if (!std::isfinite(H[k])) derivatives_ok = false;
            }
            /* The three answers of fides_wrap.hpp. */
            const bool stop      = (f == DMAX);
            const bool evaluable = !stop && std::isfinite(f) && derivatives_ok;

            if (first && !evaluable) throw start_not_evaluable{};

            if (!derivatives_ok && !stop) {
                static bool warned = false;
                if (!warned) {
                    warned = true;
                    std::fprintf(stderr, "WARNING: non-finite derivative in the fides "
                                 "local search; that point is a rejected step (it used "
                                 "to be sanitised to zero and fides read it as gtol).\n");
                }
            }

            if (evaluable) {
                if (f < best_f) { best_f = f; for (int i = 0; i < n; ++i) best_x[i] = px[i]; }
                for (int i = 0; i < n; ++i) vg[i] = g[i];
                if (want_h)
                    for (int i = 0; i < n; ++i)
                        for (int j = 0; j < n; ++j)
                            vH(i, j) = H[static_cast<size_t>(i) * n + j];
                return std::make_tuple(f, vg, vH);
            }

            if (want_h) vH = 0.0;
            if (stop) {
                /* THE CALLER'S STOP. A value fides rejects whatever it predicted
                 * -- an infinite one, which Optimizer::update_tr_radius never
                 * accepts; the finite DBL_MAX this was is accepted when fides
                 * predicts an increase (see the cost first) -- with a zero
                 * gradient: Optimizer::check_convergence reads ||g|| = 0 as gtol
                 * and the search ends on this iteration at its best point, which
                 * is what a refused evaluation has to do -- and without a single
                 * further trust-region solve. callfides_ reports it as
                 * budget_exhausted whatever fides calls it (fides_final_status). */
                vg = 0.0;
                return std::make_tuple(INF, vg, vH);
            }

            /* A POINT THAT CANNOT BE EVALUATED IS A REJECTED STEP. fides takes a
             * non-finite value as exactly that (Optimizer::update_tr_radius: the
             * radius shrinks to a quarter of the step, the step is not accepted,
             * no Hessian update) and checks the derivatives only of a finite one.
             * The gradient goes in as NaN so that no convergence test can pass on
             * it: check_convergence compares ||g|| with gatol, and the DBL_MAX and
             * ZERO gradient this used to hand over read as gtol -- the search ended
             * at the first trial point the model could not integrate, however far
             * from converged it was ("gradient norm 0.00E+00 < 1.00E-06"). */
            vg = NaN;
            return std::make_tuple(INF, vg, vH);
        };

    int code = -100;
    int iters = 0;
    try {
        fides::Optimizer opt(fun, vlb, vub, opts, happrox);
        optp = &opt;
        auto res = opt.minimize(x0);

        double fbest = std::get<0>(res);
        const auto &xres = std::get<1>(res);
        for (int i = 0; i < n; ++i) x[i] = xres[i];
        /* The best point evaluated (see best_f): fides' iterate's own value when
           nothing beat it, at the point the callback evaluated for it -- on
           [lb, ub], where fides' iterate can be a rounding outside (clo/chi). */
        if (best_f <= fbest) {
            for (int i = 0; i < n; ++i) x[i] = best_x[i];
            fbest = best_f;
        }
        if (fval) *fval = fbest;

        code  = static_cast<int>(opt.exit_flag_);
        if (ftol_on_rejection) code = static_cast<int>(fides::ExitStatus::ftol);
        iters = opt.iteration_;

        /* A non-evaluable point is NOT a convergence. A start point that cannot
         * be evaluated never gets here (start_not_evaluable below), and fides
         * accepts no step whose value is not below the current one, so the best
         * value is finite; the test stays, so that a declared optimum that is not
         * one can never be reported as a convergence (g=0 with cost=inf disguised
         * as success, the error that made the B3/B5 table lie). */
        if (!(fbest < DMAX)) code = FIDES_NO_EVALUABLE;
    } catch (const start_not_evaluable &) {
        /* Nothing was searched: x goes back as it came, the value is the
           library's "not a cost". */
        if (fval) *fval = DMAX;
        code  = FIDES_NO_EVALUABLE;
        iters = 0;
    } catch (const std::exception &e) {
        std::fprintf(stderr, "[fides] exception: %s\n", e.what());
        code = -100;
    } catch (...) {
        std::fprintf(stderr, "[fides] unknown exception\n");
        code = -100;
    }

    if (nevals_out) *nevals_out = nevals;
    if (niter_out)  *niter_out  = iters;
    return code;
}

extern "C" const char *
fidescpp_status_str(int code)
{
    /* Values of fides::ExitStatus (constants.hpp). */
    switch (code) {
        case    1: return "ftol";
        case    2: return "xtol";
        case    3: return "gtol";
        case    0: return "did_not_run";
        case   -1: return "max_iter";
        case   -2: return "max_time";
        case   -3: return "not_finite";
        case   -4: return "exceeded_boundary";
        case   -5: return "delta_too_small";
        case   -6: return "point_not_evaluable";
        case   -7: return "budget_exhausted";
        case -100: return "exception";
        default:   return "unknown";
    }
}
