/* validation/test_fides_wrap.cpp -- block 1fs.
 *
 * WHAT fides DOES WITH EACH ANSWER OF ITS CALLBACK
 * (include/method_module/fides_wrap.hpp): an evaluation, a point that cannot be
 * evaluated, and the caller's stop; and what the wrapper asks the callback for.
 * The shipped src/method_module/fides_wrap.cpp is compiled into this test and
 * linked against the vendored libfides.a, so what runs is fides itself; the
 * callback is scripted on a convex quadratic in a box,
 * f = (x0 - 1)^2 + 10 (x1 - 2)^2 on [-5, 5]^2 from (-3, 4), whose minimum (1, 2)
 * fides reaches in a handful of iterations when nothing goes wrong.
 *
 *   - A TRIAL POINT THAT CANNOT BE EVALUATED (a NaN or infinite value, or a
 *     derivative that is not finite) is a rejected step: the trust region
 *     shrinks and the search goes on to the minimum. Until 2026-10-21 the
 *     wrapper handed fides DBL_MAX with a zero gradient for it, and fides read
 *     the zero gradient as gtol: the search ended at the first such point with
 *     "gradient norm 0.00E+00 < 1.00E-06", wherever it was.
 *   - A START POINT THAT CANNOT BE EVALUATED ends the search at once, -6, x as it
 *     came, one callback (it used to cost two: a zero step evaluated it again).
 *   - THE CALLER'S STOP (DBL_MAX with zero derivatives, what callfides_' callback
 *     answers when the run-time guard refuses) ends the search on that callback,
 *     at the best point found -- no further callback.
 *   - THE COST FIRST: at a trial point the wrapper asks for the cost alone, and
 *     for the derivatives only where fides can take the step -- a cost below the
 *     current one. A trial point whose cost is not below it, or that cannot be
 *     evaluated, never has its derivatives asked for (on AMIGO B2 those cost
 *     1208 s at a point whose cost alone failed in 0.10 s).
 *   - A COST THAT IS NOT BELOW THE CURRENT ONE IS NEVER A STEP, whatever fides
 *     predicted: its subproblem can predict an increase, and its ratio then
 *     accepts one. The old answer for such a point (the current derivatives)
 *     made BFGS end not_finite on PLANG 3.1.0 and walked a Gauss-Newton search
 *     with a Hessian that has a negative eigenvalue uphill 159 times.
 *   - THE BEST POINT EVALUATED IS THE RESULT: a trial point whose cost came in
 *     below fides' iterate and whose derivatives could not be had is returned.
 *   - THE BOX: every point the callback gets, and the result, lies in [lb, ub],
 *     over 600 boxed quadratics -- fides' own trial points can be a rounding
 *     outside (2 of 12153 before 2026-10-21).
 *
 * Both modes: BFGS (H never requested) and Gauss-Newton (H from the callback).
 */
#include "fides_wrap.hpp"

#include <spdlog/sinks/ostream_sink.h>
#include <spdlog/spdlog.h>

#include <cfloat>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {

int checks = 0, failures = 0;

void check(bool cond, const char *what)
{
    ++checks;
    std::printf("%s: %s\n", cond ? "ok  " : "FAIL", what);
    if (!cond) ++failures;
}

/* What the callback answers at call k (1-based, every call counted). */
enum { ANS_EVAL = 0, ANS_NAN, ANS_INF, ANS_NAN_GRAD, ANS_NAN_HESS, ANS_STOP };

struct Script {
    int calls = 0;
    std::string kinds;           /* per call: 'C' the cost alone, 'D' with derivatives */
    double cx[64][2] = {};       /* the point of each call */
    int from = 0, to = -1;       /* calls answered with `kind` */
    int kind = ANS_EVAL;
    int stop_from = 0;           /* > 0: every call from this one on is the stop */
    int c_bump = 0;              /* > 0: the cost-alone call of this ordinal answers f + 1000 */
    int c_seen = 0, d_seen = 0;  /* ordinals so far */
    int d_nan_grad = 0;          /* > 0: the derivatives call of this ordinal has a NaN gradient */
    int d_stop_after = 0;        /* > 0: every call after that derivatives call is the stop */
    bool stopping = false;
    double scale = 1.0;          /* the cost, its gradient and Hessian times this */
    bool zero_cost = false;      /* the cost is exactly 0 everywhere, its derivatives fq's */
};

double fq(const double *x) { return (x[0] - 1.0) * (x[0] - 1.0) + 10.0 * (x[1] - 2.0) * (x[1] - 2.0); }

void cb(const double *x, double *f, double *g, double *H, void *ctx)
{
    Script *s = static_cast<Script *>(ctx);
    const int k = ++s->calls;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const bool cost_alone = (g == nullptr);

    s->kinds += cost_alone ? 'C' : 'D';
    if (k <= 64) { s->cx[k - 1][0] = x[0]; s->cx[k - 1][1] = x[1]; }
    if (cost_alone) ++s->c_seen; else ++s->d_seen;

    *f = s->zero_cost ? 0.0 : s->scale * fq(x);
    if (!cost_alone) {
        g[0] = s->scale * 2.0 * (x[0] - 1.0);
        g[1] = s->scale * 20.0 * (x[1] - 2.0);
    }
    if (H != nullptr) { H[0] = s->scale * 2.0; H[1] = 0.0; H[2] = 0.0; H[3] = s->scale * 20.0; }

    if ((s->stop_from > 0 && k >= s->stop_from) || s->stopping) {
        *f = DBL_MAX;
        if (!cost_alone) g[0] = g[1] = 0.0;
        if (H != nullptr) H[0] = H[1] = H[2] = H[3] = 0.0;
        return;
    }
    if (cost_alone && s->c_bump > 0 && s->c_seen == s->c_bump) *f += 1000.0;
    if (!cost_alone && s->d_nan_grad > 0 && s->d_seen == s->d_nan_grad) {
        g[1] = nan;
        if (s->d_stop_after > 0) s->stopping = true;
    }
    if (k < s->from || k > s->to) return;
    switch (s->kind) {
        /* a failed simulation: no value, and the gradient the old callback
           wrote for it -- zeros -- which is what made fides read gtol */
        case ANS_NAN:      *f = nan; if (!cost_alone) g[0] = g[1] = 0.0; break;
        case ANS_INF:      *f = std::numeric_limits<double>::infinity(); if (!cost_alone) g[0] = g[1] = 0.0; break;
        /* a value, and sensitivities that failed */
        case ANS_NAN_GRAD: if (!cost_alone) g[1] = nan; break;
        case ANS_NAN_HESS: if (H != nullptr) H[3] = nan; break;
        default: break;
    }
}

struct Result { int code; double x[2]; double f; long nevals; int niter; int calls; std::string kinds; };

Result run(int use_gn, Script &s)
{
    Result r{};
    double lb[2] = { -5.0, -5.0 }, ub[2] = { 5.0, 5.0 };
    r.x[0] = -3.0; r.x[1] = 4.0;
    r.f = 0.0;
    r.code = fidescpp_minimize(2, r.x, &r.f, lb, ub, cb, &s, use_gn, 200, 1.0e9, &r.nevals, &r.niter);
    r.calls = s.calls;
    r.kinds = s.kinds;
    return r;
}

bool at_min(const Result &r)
{
    return std::fabs(r.x[0] - 1.0) < 1e-4 && std::fabs(r.x[1] - 2.0) < 1e-4 && r.f < 1e-8;
}

/* ftol, xtol, gtol -- or delta_too_small (-5), where a search that has converged
   to rounding ends when no absolute tolerance stops it first: at the minimum (the
   callers also check where it ended), every further step is noise and rejected. */
bool converged(int code) { return code == 1 || code == 2 || code == 3 || code == -5; }

const char *mode(int gn) { return gn ? "GN" : "BFGS"; }

void case_trial(int use_gn, int kind, const char *what)
{
    Script s;
    s.from = 2; s.to = 3; s.kind = kind;      /* the first callbacks at trial points */
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line,
                  "%s, %s: the search goes on to the minimum (code %d, x = (%.6g, %.6g), f = %.3g, "
                  "%d callbacks)", mode(use_gn), what, r.code, r.x[0], r.x[1], r.f, r.calls);
    check(converged(r.code) && at_min(r) && r.calls > 3, line);
}

void case_start(int use_gn, int kind, const char *what)
{
    Script s;
    if (kind == ANS_STOP) s.stop_from = 1;
    else { s.from = 1; s.to = 1; s.kind = kind; }
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line,
                  "%s, %s at the start point: -6 at once, x as it came, one callback (code %d, "
                  "x = (%.6g, %.6g), %d callbacks)", mode(use_gn), what, r.code, r.x[0], r.x[1], r.calls);
    check(r.code == -6 && r.x[0] == -3.0 && r.x[1] == 4.0 && r.calls == 1 && r.f == DBL_MAX, line);
}

void case_stop(int use_gn)
{
    Script s;
    s.stop_from = 4;
    Result r = run(use_gn, s);
    const double f0 = 56.0;
    char line[320];
    std::snprintf(line, sizeof line,
                  "%s, the caller's stop at callback 4: no callback after it, the best point so far "
                  "(%d callbacks, f = %.6g < f0 = %.6g, code %d)", mode(use_gn), r.calls, r.f, f0, r.code);
    check(r.calls == 4 && r.f < f0 && std::fabs(r.f - fq(r.x)) <= 1e-12 * (1.0 + r.f), line);
}

void case_clean(int use_gn)
{
    Script s;
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line, "%s, every callback an evaluation: converged at the minimum (code %d, "
                  "%d callbacks: %s)", mode(use_gn), r.code, r.calls, r.kinds.c_str());
    check(converged(r.code) && at_min(r), line);
}

/* Every trial point is asked for its cost first, and the derivatives come only
   right after a cost alone, at the same point. */
void case_cost_first(int use_gn)
{
    Script s;
    Result r = run(use_gn, s);
    bool shape = r.kinds.size() > 1 && r.kinds[0] == 'D';
    for (size_t k = 1; k < r.kinds.size() && shape; ++k)
        if (r.kinds[k] == 'D' && !(r.kinds[k - 1] == 'C' && s.cx[k][0] == s.cx[k - 1][0]
                                   && s.cx[k][1] == s.cx[k - 1][1]))
            shape = false;
    char line[320];
    std::snprintf(line, sizeof line, "%s, the cost first at every trial point, the derivatives right after it at "
                  "the same point (%s)", mode(use_gn), r.kinds.c_str());
    check(shape && r.kinds.find('C') != std::string::npos, line);
}

/* A trial point whose cost is not below the current one: no derivatives asked. */
void case_bump(int use_gn)
{
    Script s;
    s.c_bump = 1;                              /* the first trial point costs 1000 more */
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line, "%s, a trial point whose cost is not below the current one: its derivatives "
                  "are never asked for, and the search goes on to the minimum (%s, code %d)", mode(use_gn),
                  r.kinds.c_str(), r.code);
    check(r.kinds.size() > 3 && r.kinds.compare(0, 3, "DCC") == 0 && converged(r.code) && at_min(r), line);
}

/* A trial point that cannot be evaluated: no derivatives asked either. */
void case_nan_cost(int use_gn)
{
    Script s;
    s.from = 2; s.to = 2; s.kind = ANS_NAN;
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line, "%s, a trial point whose cost cannot be evaluated: its derivatives are never "
                  "asked for (%s)", mode(use_gn), r.kinds.c_str());
    check(r.kinds.size() > 3 && r.kinds.compare(0, 3, "DCC") == 0 && converged(r.code) && at_min(r), line);
}

/* The best point evaluated is the result: the first trial point improves on the
   start, its derivatives fail, and the caller stops the search right after. */
void case_best(int use_gn)
{
    Script s;
    s.d_nan_grad = 2;                          /* the derivatives of the first accepted trial point fail */
    s.d_stop_after = 1;                        /* and every later call is the stop */
    Result r = run(use_gn, s);
    /* the point of the cost-alone call that preceded the failed derivatives call */
    size_t k = r.kinds.find("CD", 1);
    bool ok = (k != std::string::npos);
    double fx = ok ? fq(s.cx[k]) : 0.0;
    char line[360];
    std::snprintf(line, sizeof line, "%s, a trial point whose cost improved and whose derivatives failed is the "
                  "result (%s; x = (%.6g, %.6g), f = %.6g; that point (%.6g, %.6g), f = %.6g)", mode(use_gn),
                  r.kinds.c_str(), r.x[0], r.x[1], r.f, ok ? s.cx[k][0] : 0.0, ok ? s.cx[k][1] : 0.0, fx);
    check(ok && r.x[0] == s.cx[k][0] && r.x[1] == s.cx[k][1] && r.f == fx && fx < 56.0, line);
}

/* Convergence is relative to the cost: the same quadratic times 1e-6 -- the scale
   of an SSR below one, of a zero-residual problem near its optimum, of a VEP
   ||R|| -- converges as far, relatively, as the unscaled one (which reaches 1e-13
   or below). fides' absolute fatol = 1e-8 and gatol = 1e-6 stopped it early. */
void case_scale(int use_gn)
{
    Script s;
    s.scale = 1e-6;
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line, "%s, the quadratic times 1e-6 converges as far as the unscaled one: f = %.3g "
                  "(< 1e-19), x = (%.9g, %.9g), code %d, %d callbacks", mode(use_gn), r.f, r.x[0], r.x[1],
                  r.code, r.calls);
    check(converged(r.code) && r.f < 1e-19 && std::fabs(r.x[0] - 1.0) < 1e-6 && std::fabs(r.x[1] - 2.0) < 1e-6,
          line);
}

/* A COST OF EXACTLY 0 THAT DOES NOT CHANGE ends the search on ftol. With both
   absolute tolerances at 0 the test is |f - f_prev| < frtol |f_prev|, which is
   never true when f_prev is 0: a VEP cost (||R||) is exactly 0 at the
   parameters that made the data, and a search held there by a gradient that is
   not 0 (||R|| is not differentiable at R = 0) rejected step after step until
   its radius was too small. fatol = DBL_MIN is the floor: 0 against 0 is ftol at
   the first rejected step, and above |f_prev| ~ 3e-284 the sum
   DBL_MIN + frtol |f_prev| rounds to frtol |f_prev|, so nothing else moves. */
void case_zero_cost(int use_gn)
{
    Script s;
    s.zero_cost = true;
    Result r = run(use_gn, s);
    char line[320];
    std::snprintf(line, sizeof line, "%s, a cost of exactly 0 with a gradient that is not: ftol at the first "
                  "rejected step, at the start point (code %d, %d callbacks: %s, x = (%.6g, %.6g), f = %g)",
                  mode(use_gn), r.code, r.calls, r.kinds.c_str(), r.x[0], r.x[1], r.f);
    check(r.code == 1 && r.calls == 2 && r.x[0] == -3.0 && r.x[1] == 4.0 && r.f == 0.0, line);
}

/* EVERY POINT THE CALLBACK GETS IS IN [lb, ub], and so is what the search
   returns. fides makes a trial point as x + s + s0 and can land a rounding
   outside the box -- on VEP P1 in the log variant an iterate 1 ulp above its
   bound ended the run with ERROR[60] under HPCOPT_CHECK_BOX=1. 600 deterministic
   problems (xorshift-seeded): n = 6, rotated quadratics whose minimum lies inside
   or outside a box with bounds at log 2, 0, 1e-7, -3.3, ..., both modes. */
uint64_t box_s = 88172645463325252ull;
double box_rand() { box_s ^= box_s << 13; box_s ^= box_s >> 7; box_s ^= box_s << 17;
                    return (box_s >> 11) * (1.0 / 9007199254740992.0); }
const int BN = 6;
struct BoxP { double lb[BN], ub[BN], c[BN], A[BN][BN]; long calls = 0, out = 0; };

void box_cb(const double *x, double *f, double *g, double *H, void *ctx)
{
    BoxP *p = static_cast<BoxP *>(ctx);
    double r[BN];
    ++p->calls;
    for (int i = 0; i < BN; ++i)
        if (!(x[i] >= p->lb[i] && x[i] <= p->ub[i])) ++p->out;
    for (int i = 0; i < BN; ++i) {
        r[i] = 0.0;
        for (int j = 0; j < BN; ++j) r[i] += p->A[i][j] * (x[j] - p->c[j]);
    }
    *f = 0.0;
    for (int i = 0; i < BN; ++i) *f += r[i] * r[i];
    if (g != nullptr)
        for (int j = 0; j < BN; ++j) {
            g[j] = 0.0;
            for (int i = 0; i < BN; ++i) g[j] += 2.0 * p->A[i][j] * r[i];
        }
    if (H != nullptr)
        for (int a = 0; a < BN; ++a)
            for (int b = 0; b < BN; ++b) {
                double h = 0.0;
                for (int i = 0; i < BN; ++i) h += 2.0 * p->A[i][a] * p->A[i][b];
                H[a * BN + b] = h;
            }
}

void case_box()
{
    const double bounds[] = { 0.6931471805599453, 0.0, 1e-7, -3.3, 1234.5, 2.302585092994046,
                              -36.04365338911715, 1.0, 0.1, 5.0 };
    long calls = 0, out = 0, xout = 0, code4 = 0;
    box_s = 88172645463325252ull;
    for (int gn = 0; gn <= 1; ++gn)
        for (int k = 0; k < 300; ++k) {
            BoxP p;
            for (int i = 0; i < BN; ++i) {
                double u = bounds[static_cast<int>(box_rand() * 10)];
                double w = (1.0 + std::fabs(u)) * (0.1 + 3.0 * box_rand());
                if (box_rand() < 0.5) { p.ub[i] = u; p.lb[i] = u - w; } else { p.lb[i] = u; p.ub[i] = u + w; }
                p.c[i] = p.lb[i] + (p.ub[i] - p.lb[i]) * (-1.0 + 3.0 * box_rand());
                for (int j = 0; j < BN; ++j) p.A[i][j] = (i == j ? 1.0 : 0.0) + 0.8 * (box_rand() - 0.5);
            }
            double x[BN], f;
            long ne;
            int it;
            for (int i = 0; i < BN; ++i) x[i] = p.lb[i] + (p.ub[i] - p.lb[i]) * box_rand();
            int code = fidescpp_minimize(BN, x, &f, p.lb, p.ub, box_cb, &p, gn, 300, 1.0e9, &ne, &it);
            calls += p.calls;
            out += p.out;
            if (code == -4) ++code4;
            for (int i = 0; i < BN; ++i) if (!(x[i] >= p.lb[i] && x[i] <= p.ub[i])) ++xout;
        }
    /* exceeded_boundary is fides' own end for an iterate a rounding outside its
       box (Optimizer::update); the search's result is then still the best point
       evaluated, on the box. It stays rare: at most 1 % of the searches. */
    char line[320];
    std::snprintf(line, sizeof line, "600 boxed quadratics: every callback point in [lb, ub] (%ld of %ld outside), "
                  "every result in it (%ld coordinates outside); exceeded_boundary in %ld (at most 6)", out, calls,
                  xout, code4);
    check(out == 0 && xout == 0 && code4 <= 6, line);
}

/* A COST THAT IS NOT BELOW THE CURRENT ONE IS NEVER A STEP, whatever fides
   predicted for it. fides accepts a step on a positive ratio (f + qpval - fval_) /
   qpval_, and its subproblem can predict an increase (qpval_ > 0) when the
   Hessian is not positive definite -- in rounding, BFGS on PLANG 3.1.0 -- so an
   increase is then accepted. The wrapper used to answer such a point with the
   current point's derivatives: BFGS took y = g - g = 0 and filled its Hessian
   with NaN (not_finite in all 4 BFGS runs on PLANG 3.1.0), and Gauss-Newton went
   on from a point whose gradient and Hessian were another's. Here, Gauss-Newton
   with a Hessian that is not the cost's and has a negative eigenvalue (-0.061,
   1.21, 2.41, 5.37): f = |A (x - c)|^2 + 0.5 sum sin(2 x_i) on a box, n = 4,
   a problem drawn by an xorshift search (S1/build/probe/probe_pos2.cpp, k = 135)
   whose search the old answer walked uphill 159 times to max_iter. fides' own
   iteration table, captured from its logger, is what tells an accepted step. */
struct UpP {
    double lb[4], ub[4], c[4], x0[4], A[16], H[16];
};

void up_cb(const double *x, double *f, double *g, double *H, void *ctx)
{
    const UpP *p = static_cast<const UpP *>(ctx);
    double r[4];
    for (int i = 0; i < 4; ++i) {
        r[i] = 0.0;
        for (int j = 0; j < 4; ++j) r[i] += p->A[i * 4 + j] * (x[j] - p->c[j]);
    }
    *f = 0.0;
    for (int i = 0; i < 4; ++i) *f += r[i] * r[i] + 0.5 * std::sin(2.0 * x[i]);
    if (g != nullptr)
        for (int j = 0; j < 4; ++j) {
            g[j] = std::cos(2.0 * x[j]);
            for (int i = 0; i < 4; ++i) g[j] += 2.0 * p->A[i * 4 + j] * r[i];
        }
    if (H != nullptr)
        for (int k = 0; k < 16; ++k) H[k] = p->H[k];
}

void case_uphill()
{
    const UpP p = {
        { -0x1.1cd4056804d7bp+2, -0x1.aff3d93ee55cep+1, -0x1.185a9d91d59fdp+2, -0x1.a4bbbbe3fbcc6p+1 },
        {  0x1.e667bdb28be45p+1,  0x1.8f410bd34f2a8p+1,  0x1.2727a6114ed89p+2,  0x1.22a367f3a5b2p+2 },
        { -0x1.5367a27e221d8p+1, -0x1.69742be828554p+1, -0x1.c30a067c8248bp+0,  0x1.56597c1091943p+0 },
        { -0x1.8a97ec2bfde3ap+0, -0x1.4ba5efb31d7d4p-1,  0x1.f6c7833339116p+1, -0x1.7c0d1c7730d5bp+0 },
        {  0x1.2fdfc390420bep+0,  0x1.3f8e1411f9ba9p-2,  0x1.845a9a165a30dp-3, -0x1.690975db4d5c7p-2,
           0x1.83082ea25c964p-3,  0x1.c0500cd50d0b3p-1, -0x1.78ce945c33e35p-3,  0x1.a85fcde3bb3d8p-2,
           0x1.88b6f50f1536p-2,   0x1.afd8ccbbfa31dp-2,  0x1.4109a411b67eap+0,  0x1.3cec6e3f84b45p-2,
          -0x1.174a6c1e7a18dp-5,  0x1.a5e07fbae5974p-2, -0x1.a53afd2b2a719p-2,  0x1.a64e54eb5d0bcp-1 },
        {  0x1.04dc20002b7d9p-1, -0x1.a38425e8823acp-2, -0x1.dfb5ee46f5f4p-2,   0x1.a2b466b93bce6p-1,
          -0x1.a38425e8823acp-2,  0x1.537682e6bc73ap+0, -0x1.873a616adc1b4p-1,  0x1.15cb488da10bp-4,
          -0x1.dfb5ee46f5f4p-2,  -0x1.873a616adc1b4p-1,  0x1.dd82e7c406c8fp+0, -0x1.017784b642b2p-4,
           0x1.a2b466b93bce6p-1,  0x1.15cb488da10bp-4,  -0x1.017784b642b2p-4,   0x1.4e5b8e7dba40cp+2 },
    };
    double x[4] = { p.x0[0], p.x0[1], p.x0[2], p.x0[3] }, f = 0.0;
    long ne = 0;
    int it = 0;

    std::ostringstream log;
    auto previous = spdlog::default_logger();
    spdlog::set_default_logger(std::make_shared<spdlog::logger>(
        "fides_capture", std::make_shared<spdlog::sinks::ostream_sink_mt>(log)));
    int code = fidescpp_minimize(4, x, &f, p.lb, p.ub, up_cb, const_cast<UpP *>(&p), 1, 300, 1.0e9, &ne, &it);
    spdlog::set_default_logger(previous);

    /* the rows of fides' iteration table:
       iter | fval | fval diff | pred diff | tr ratio | ... | accept */
    int rows = 0, predicted_up = 0, accepted_up = 0;
    std::istringstream in(log.str());
    for (std::string line; std::getline(in, line);) {
        std::vector<std::string> col;
        size_t from = 0;
        for (size_t bar; (bar = line.find('|', from)) != std::string::npos; from = bar + 1)
            col.push_back(line.substr(from, bar - from));
        col.push_back(line.substr(from));
        if (col.size() != 14 || col[2].find("fval diff") != std::string::npos) continue;
        char *end = nullptr;
        double fdiff = std::strtod(col[2].c_str(), &end), pdiff = std::strtod(col[3].c_str(), nullptr);
        if (end == col[2].c_str()) continue;
        ++rows;
        if (pdiff > 0.0) ++predicted_up;
        if (fdiff > 0.0 && std::atoi(col[13].c_str()) == 1) ++accepted_up;
    }
    char line[360];
    std::snprintf(line, sizeof line, "GN, a Hessian with a negative eigenvalue: fides predicts an increase (%d of %d "
                  "steps), and no step that raises the cost is accepted (%d), the search ends on its own tests "
                  "(code %d, %d iterations, f = %.6g)", predicted_up, rows, accepted_up, code, it, f);
    check(rows > 0 && predicted_up > 0 && accepted_up == 0 && converged(code) && f < 0.0, line);
}

} // namespace

int main()
{
    case_box();
    case_uphill();
    for (int gn = 0; gn <= 1; ++gn) {
        case_clean(gn);
        case_trial(gn, ANS_NAN, "a NaN value at the first trial callbacks");
        case_trial(gn, ANS_INF, "an infinite value at the first trial callbacks");
        case_trial(gn, ANS_NAN_GRAD, "a NaN gradient at the first trial callbacks");
        if (gn) case_trial(gn, ANS_NAN_HESS, "a NaN Hessian at the first trial callbacks");
        case_start(gn, ANS_NAN, "a NaN value");
        case_start(gn, ANS_STOP, "the caller's stop");
        case_stop(gn);
        case_cost_first(gn);
        case_bump(gn);
        case_nan_cost(gn);
        case_best(gn);
        case_scale(gn);
        case_zero_cost(gn);
    }
    std::printf("%s: test_fides_wrap: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
