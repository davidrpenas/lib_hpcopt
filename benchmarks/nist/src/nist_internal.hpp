#ifndef NIST_INTERNAL_HPP
#define NIST_INTERNAL_HPP

namespace nist { namespace detail {

// yhat: m elementos. x: m * n_predictors, column-major.
void model(int id, const double* b, const double* x, int m, double* yhat);

// J: m x n, column-major. Derivatives of the MODEL with respect to b; since
// R = yhat - y, the Jacobian of the residuals is the same.
void model_jacobian(int id, const double* b, const double* x,
                    int m, int n, double* J);

}} // namespace nist::detail

#endif
