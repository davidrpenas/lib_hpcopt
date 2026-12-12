#include "nist/nist.hpp"
#include "nist_data.hpp"
#include "nist_internal.hpp"

#include <cmath>
#include <vector>

namespace nist {

namespace {
const detail::ProblemData& data_of(int id) {
    if (id < 1 || id > kNumProblems)
        throw std::out_of_range("nist::problem: id outside [1, 27]");
    return detail::kProblems[id - 1];
}
} // namespace

Problem problem(int id) {
    const detail::ProblemData& d = data_of(id);
    Problem p{};
    p.id           = id;
    p.name         = d.name;
    p.dim          = d.dim;
    p.m            = d.m;
    p.n_predictors = d.n_predictors;
    p.lb           = d.lb;
    p.ub           = d.ub;
    p.xbst         = d.xbst;
    p.fbst         = d.fbst;
    p.b0           = d.b0;
    p.b1           = d.b1;
    p.difficulty   = d.difficulty;
    p.x_data       = d.x_data;
    p.y_data       = d.y_data;
    return p;
}

Problem problem(int id, const double* lb, const double* ub) {
    Problem p = problem(id);
    p.lb = lb;
    p.ub = ub;
    return p;
}

// Literal translation of ssr_objective (nist_load.m:71-82):
//     R = nist_model(name, b, x) - y;
//     f = sum(R.^2);
//     if ~isreal(f) || ~isfinite(f), f = 1e300; R = 1e150*ones(size(y)); end
// MATLAB goes complex where C++ gives NaN; both cases fall into !isfinite.

double ssr(int id, const double* b) {
    const detail::ProblemData& d = data_of(id);
    // Mode 1: does not expose R to the caller and allocates no memory per call.
    //
    // R is still materialised: not materialising it at all would need
    // detail::model to evaluate point by point, which would break the literal
    // correspondence with nist_model.m, which is vectorised. Literalness wins,
    // and the real cost -- the allocation -- is removed with a reused
    // thread_local buffer. The largest m of the 27 problems is 250.
    static thread_local std::vector<double> scratch(256);
    if ((int)scratch.size() < d.m) scratch.resize((std::size_t)d.m);

    detail::model(id, b, d.x_data, d.m, scratch.data());
    double f = 0.0;
    for (int i = 0; i < d.m; ++i) {
        const double r = scratch[i] - d.y_data[i];
        f += r * r;
    }
    if (!std::isfinite(f)) f = 1e300;
    return f;
}

double ssr_residuals(int id, const double* b, double* R_out) {
    const detail::ProblemData& d = data_of(id);
    detail::model(id, b, d.x_data, d.m, R_out);
    double f = 0.0;
    for (int i = 0; i < d.m; ++i) {
        R_out[i] -= d.y_data[i];
        f += R_out[i] * R_out[i];
    }
    if (!std::isfinite(f)) {
        f = 1e300;
        for (int i = 0; i < d.m; ++i) R_out[i] = 1e150;
    }
    return f;
}

// The port's choice (no MEIGO equivalent: fjac is empty for these problems,
// so there is no behaviour to mirror): when the invalidity guard fires,
// ssr_residuals already replaces every R[i] by the sentinel 1e150.
// model_jacobian has no guard of its own and, at a point that fires it (e.g.
// bennett5 with b2 + x < 0), gives NaN in all 462 entries of the Jacobian. A
// consumer computing 2*J'*R (mode 3 is the entry point of lsqnonlin/nl2sol,
// and the optimizer DOES visit these points) would get NaN. The whole
// Jacobian is set to zero when the guard fires, consistent with the
// residuals already being a sentinel: a null Jacobian pushes the optimizer
// away from the point without propagating NaN.
void residuals_jacobian(int id, const double* b, double* R_out, double* J_out) {
    const detail::ProblemData& d = data_of(id);
    const double f = ssr_residuals(id, b, R_out);
    detail::model_jacobian(id, b, d.x_data, d.m, d.dim, J_out);
    if (f == 1e300) {
        const std::size_t n_entries = (std::size_t)d.m * (std::size_t)d.dim;
        for (std::size_t k = 0; k < n_entries; ++k) J_out[k] = 0.0;
    }
}

} // namespace nist
