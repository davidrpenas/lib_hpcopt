#ifndef NIST_NIST_HPP
#define NIST_NIST_HPP

#include <stdexcept>

namespace nist {

inline constexpr int kNumProblems = 27;

// Fields mirroring those of nist_load.m. `fun` does not survive (a data struct
// has no closures): it becomes the free functions below.
struct Problem {
    int           id;           // 1..27
    const char*   name;
    int           dim;          // n parameters
    int           m;            // n observations
    int           n_predictors; // 1, except nelson (2)
    const double* lb;           // n
    const double* ub;           // n
    const double* xbst;         // n, certified parameters
    double        fbst;         // certified SSR
    const double* b0;           // n, NIST start 1
    const double* b1;           // n, NIST start 2
    const char*   difficulty;
    const double* x_data;       // m * n_predictors, column-major
    const double* y_data;       // m
};

// Lifetime: with the bounds overload, lb/ub of the returned Problem point to
// the caller's arrays, not to copies. They must stay alive while it is used.
Problem problem(int id);
Problem problem(int id, const double* lb, const double* ub);

// Three call modes — the literal equivalent of the nargout-aware p.fun.
double ssr(int id, const double* b);
double ssr_residuals(int id, const double* b, double* R_out);

// Mode 3 (the entry point of lsqnonlin/nl2sol). When the invalidity guard
// fires (residuals replaced by the sentinel 1e150, see ssr_residuals), the
// analytic Jacobian has NO guard of its own and would give NaN in all its
// entries. MEIGO has no behaviour to mirror here (fjac is empty for these
// problems). The port's choice: J_out is set entirely to zero when the guard
// fires, consistent with R already being a sentinel — so 2*J'*R does not
// propagate NaN to an external consumer.
void residuals_jacobian(int id, const double* b, double* R_out, double* J_out);

} // namespace nist

#endif
