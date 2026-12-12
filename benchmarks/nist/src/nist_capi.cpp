// Exception-free C seam over the C++17 NIST StRD port. Contract, layout and
// sentinel notes live in nist_capi.h, next to the declarations; this file only
// adds what is specific to the implementation.
//
// Every entry point is a try/catch(...) around a call into namespace nist.
// catch(...) and not catch(const std::exception&): the point is that NOTHING
// crosses back into a C frame, including an exception type the port does not
// document today and might throw tomorrow.
//
// The wrappers copy out of the port's static tables rather than handing back
// pointers into them (except *name, a string literal). The port's own
// documentation warns that Problem::lb/ub can alias caller memory in the
// two-argument overload; copying keeps that lifetime question out of C.

#include "nist/nist_capi.h"
#include "nist/nist.hpp"

#include <cmath>
#include <limits>

namespace {
inline double capi_nan()
{
    return std::numeric_limits<double>::quiet_NaN();
}
} // namespace

extern "C" {

int nist_c_num_problems(void)
{
    try {
        return nist::kNumProblems;
    } catch (...) {
        return -1;
    }
}

int nist_c_info(int id, int *n, int *m, const char **name, double *fbst)
{
    try {
        // nist::problem() throws std::out_of_range for id outside 1..27, so
        // the id check is the port's and cannot drift away from it.
        const nist::Problem p = nist::problem(id);
        if (n    != nullptr) *n    = p.dim;
        if (m    != nullptr) *m    = p.m;
        if (name != nullptr) *name = p.name;   // string literal, static storage
        if (fbst != nullptr) *fbst = p.fbst;
        return 0;
    } catch (...) {
        return -1;
    }
}

int nist_c_bounds(int id, double *lb, double *ub)
{
    try {
        const nist::Problem p = nist::problem(id);
        for (int j = 0; j < p.dim; ++j) {
            if (lb != nullptr) lb[j] = p.lb[j];
            if (ub != nullptr) ub[j] = p.ub[j];
        }
        return 0;
    } catch (...) {
        return -1;
    }
}

int nist_c_start(int id, int which, double *b)
{
    try {
        if (b == nullptr) return -1;
        const nist::Problem p = nist::problem(id);
        const double *src = nullptr;
        switch (which) {
        case 0:  src = p.b0;   break;   // NIST start 1
        case 1:  src = p.b1;   break;   // NIST start 2
        case 2:  src = p.xbst; break;   // certified parameters
        default: return -1;
        }
        if (src == nullptr) return -1;
        for (int j = 0; j < p.dim; ++j) b[j] = src[j];
        return 0;
    } catch (...) {
        return -1;
    }
}

double nist_c_ssr(int id, const double *b)
{
    try {
        if (b == nullptr) return capi_nan();
        return nist::ssr(id, b);
    } catch (...) {
        return capi_nan();
    }
}

double nist_c_ssr_residuals(int id, const double *b, double *R)
{
    try {
        if (b == nullptr || R == nullptr) return capi_nan();
        return nist::ssr_residuals(id, b, R);
    } catch (...) {
        return capi_nan();
    }
}

int nist_c_residuals_jacobian(int id, const double *b, double *R, double *J)
{
    try {
        if (b == nullptr || R == nullptr || J == nullptr) return -1;
        // No transposition: nist::residuals_jacobian already writes
        // J[i + j*m], which is what calcj_ and fides.gn read.
        nist::residuals_jacobian(id, b, R, J);
        return 0;
    } catch (...) {
        return -1;
    }
}

double nist_c_ssr_residuals_jacobian(int id, const double *b, double *R, double *J)
{
    try {
        if (b == nullptr || R == nullptr || J == nullptr) return capi_nan();

        int m = 0;
        // The size is the port's, read before the call, because the loop below
        // is what turns R into the cost and a wrong m would silently sum the
        // wrong number of terms.
        const nist::Problem p = nist::problem(id);
        m = p.m;

        nist::residuals_jacobian(id, b, R, J);

        // THE PORT'S OWN ACCUMULATION, REPRODUCED ON THE PORT'S OWN OUTPUT.
        // nist::ssr_residuals sums `f += R[i]*R[i]` over i ascending in double,
        // and this file is compiled with -ffp-contract=off (Makefile,
        // NIST_CXXFLAGS), so the loop below cannot be contracted into an FMA
        // either. Same operands, same order, same rounding: bit-identical to
        // the f nist::ssr_residuals computed and discarded inside
        // nist::residuals_jacobian. validation/test_nist_bench.c asserts that
        // equality against the (r)-only route rather than leaving it as a claim.
        double f = 0.0;
        for (int i = 0; i < m; ++i) f += R[i] * R[i];

        // THE GUARD, RECOGNISED AND NOT RECOMPUTED. When the port's invalidity
        // guard fires, ssr_residuals has already replaced every residual with
        // the literal 1e150 and returned 1e300 -- and the sum of m copies of
        // 1e300 is 1.4e301 for misra1a and 2.5e302 for gauss1, both FINITE.
        // Testing isfinite(f) alone would therefore hand back a huge cost where
        // the port says "not evaluable", and nist_bench.c, which compares with
        // == 1e300, would take the point as evaluable with a Jacobian that is
        // identically zero. The sentinel is a documented part of this seam's
        // contract (see nist_capi.h), so it is read as one: every residual
        // exactly 1e150 is the guard, and nothing else is.
        bool sentinel = (m > 0);
        for (int i = 0; i < m; ++i) {
            if (R[i] != 1e150) { sentinel = false; break; }
        }
        if (sentinel || !std::isfinite(f)) f = 1e300;
        return f;
    } catch (...) {
        return capi_nan();
    }
}

} // extern "C"
