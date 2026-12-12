#include "nist_internal.hpp"

#include <cmath>

// Partial derivatives of the model with respect to b. Since R = yhat - y, the
// Jacobian of the residuals is that of the model.
//
// J is m x n column-major: J[j*m + i] = d yhat_i / d b_{j+1}

namespace nist { namespace detail {

void model_jacobian(int id, const double* b, const double* xd,
                    int m, int n, double* J) {
    auto B  = [&](int i) { return b[i - 1]; };
    auto Jm = [&](int i, int j) -> double& { return J[(j - 1) * m + i]; };
    (void)n;

    switch (id) {
    // Same order of the cases and same grouping as nist_models.cpp: the pairs
    // MATLAB keeps separate are separate, only lanczos and gauss are grouped.
    // So the two files read side by side.
        case 18: { // misra1a: yhat = b1*(1 - exp(-b2 x))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double e = std::exp(-B(2) * x);
                Jm(i,1) = 1.0 - e;
                Jm(i,2) = B(1) * x * e;
            }
            break;
        }
        case 19: { // misra1b: yhat = b1*(1 - u^-2), u = 1 + b2 x/2
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double u = 1.0 + B(2) * x / 2.0;
                Jm(i,1) = 1.0 - 1.0 / (u * u);
                Jm(i,2) = B(1) * x / (u * u * u);
            }
            break;
        }
        case 20: { // misra1c: yhat = b1*(1 - u^-1/2), u = 1 + 2 b2 x
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double u = 1.0 + 2.0 * B(2) * x;
                const double s = std::sqrt(u);
                Jm(i,1) = 1.0 - 1.0 / s;
                Jm(i,2) = B(1) * x / (u * s);          // x * u^{-3/2}
            }
            break;
        }
        case 21: { // misra1d: yhat = b1 b2 x/(1 + b2 x)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double d = 1.0 + B(2) * x;
                Jm(i,1) = B(2) * x / d;
                Jm(i,2) = B(1) * x / (d * d);
            }
            break;
        }
        case 4: { // danwood: yhat = b1 x^b2
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double p = std::pow(x, B(2));
                Jm(i,1) = p;
                Jm(i,2) = B(1) * p * std::log(x);
            }
            break;
        }
        case 27: { // boxbod: yhat = b1*(1 - exp(-b2 x)) — same as misra1a
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double e = std::exp(-B(2) * x);
                Jm(i,1) = 1.0 - e;
                Jm(i,2) = B(1) * x * e;
            }
            break;
        }
        case 2: { // chwirut1: yhat = exp(-b1 x)/(b2 + b3 x)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double e = std::exp(-B(1) * x);
                const double d = B(2) + B(3) * x;
                Jm(i,1) = -x * e / d;
                Jm(i,2) = -e / (d * d);
                Jm(i,3) = -x * e / (d * d);
            }
            break;
        }
        case 3: { // chwirut2: yhat = exp(-b1 x)/(b2 + b3 x) — same as chwirut1
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double e = std::exp(-B(1) * x);
                const double d = B(2) + B(3) * x;
                Jm(i,1) = -x * e / d;
                Jm(i,2) = -e / (d * d);
                Jm(i,3) = -x * e / (d * d);
            }
            break;
        }
        case 23: { // rat42: yhat = b1/(1 + E), E = exp(b2 - b3 x)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double E = std::exp(B(2) - B(3) * x);
                const double d = 1.0 + E;
                Jm(i,1) = 1.0 / d;
                Jm(i,2) = -B(1) * E / (d * d);
                Jm(i,3) =  B(1) * x * E / (d * d);
            }
            break;
        }
        case 16: { // mgh10: yhat = b1 exp(b2/(x + b3))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double w = x + B(3);
                const double E = std::exp(B(2) / w);
                Jm(i,1) = E;
                Jm(i,2) = B(1) * E / w;
                Jm(i,3) = -B(1) * E * B(2) / (w * w);
            }
            break;
        }
        case 22: { // nelson: yhat = b1 - b2 x1 exp(-b3 x2)
            const double* x1 = xd;
            const double* x2 = xd + m;
            for (int i = 0; i < m; ++i) {
                const double E = std::exp(-B(3) * x2[i]);
                Jm(i,1) = 1.0;
                Jm(i,2) = -x1[i] * E;
                Jm(i,3) =  B(2) * x1[i] * x2[i] * E;
            }
            break;
        }
        case 1: { // bennett5: yhat = b1 u^p, u = b2 + x, p = -1/b3
            for (int i = 0; i < m; ++i) {
                const double u = B(2) + xd[i];
                const double p = -1.0 / B(3);
                const double up = std::pow(u, p);
                Jm(i,1) = up;
                Jm(i,2) = B(1) * p * std::pow(u, p - 1.0);
                Jm(i,3) = B(1) * up * std::log(u) / (B(3) * B(3));
            }
            break;
        }
        case 5: { // eckerle4: yhat = (b1/b2) exp(-q/(2 b2^2)), q = (x-b3)^2
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double d  = x - B(3);
                const double q  = d * d;
                const double b2 = B(2);
                const double E  = std::exp(-q / (2.0 * b2 * b2));
                Jm(i,1) = E / b2;
                Jm(i,2) = B(1) * E * (-1.0 / (b2 * b2) + q / (b2 * b2 * b2 * b2));
                Jm(i,3) = (B(1) / b2) * E * (d / (b2 * b2));
            }
            break;
        }
        case 24: { // rat43: yhat = b1 d^{-1/b4}, d = 1 + exp(b2 - b3 x)
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double E  = std::exp(B(2) - B(3) * x);
                const double d  = 1.0 + E;
                const double p  = -1.0 / B(4);
                const double dp = std::pow(d, p);
                const double dp1 = std::pow(d, p - 1.0);
                Jm(i,1) = dp;
                Jm(i,2) = B(1) * p * dp1 * E;
                Jm(i,3) = -B(1) * p * dp1 * x * E;
                Jm(i,4) = B(1) * dp * std::log(d) / (B(4) * B(4));
            }
            break;
        }
        case 15: { // mgh09: yhat = b1 (x^2 + x b2)/(x^2 + x b3 + b4)
            for (int i = 0; i < m; ++i) {
                const double x   = xd[i];
                const double num = x * x + x * B(2);
                const double den = x * x + x * B(3) + B(4);
                Jm(i,1) = num / den;
                Jm(i,2) = B(1) * x / den;
                Jm(i,3) = -B(1) * num * x / (den * den);
                Jm(i,4) = -B(1) * num / (den * den);
            }
            break;
        }
        case 25: { // roszman1: yhat = b1 - b2 x - (1/pi) atan(b3/(x - b4))
            const double pi = 3.14159265358979323846;
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double w = x - B(4);
                const double t = B(3) / w;
                const double g = 1.0 / (1.0 + t * t);
                Jm(i,1) = 1.0;
                Jm(i,2) = -x;
                Jm(i,3) = -(1.0 / pi) * g / w;
                Jm(i,4) = -(1.0 / pi) * g * (B(3) / (w * w));
            }
            break;
        }
        case 11: { // kirby2: (b1 + b2 x + b3 x^2)/(1 + b4 x + b5 x^2)
            for (int i = 0; i < m; ++i) {
                const double x   = xd[i];
                const double x2  = x * x;
                const double num = B(1) + B(2) * x + B(3) * x2;
                const double den = 1.0 + B(4) * x + B(5) * x2;
                Jm(i,1) = 1.0 / den;
                Jm(i,2) = x   / den;
                Jm(i,3) = x2  / den;
                Jm(i,4) = -num * x  / (den * den);
                Jm(i,5) = -num * x2 / (den * den);
            }
            break;
        }
        case 17: { // mgh17: b1 + b2 exp(-b4 x) + b3 exp(-b5 x)
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double E4 = std::exp(-B(4) * x);
                const double E5 = std::exp(-B(5) * x);
                Jm(i,1) = 1.0;
                Jm(i,2) = E4;
                Jm(i,3) = E5;
                Jm(i,4) = -B(2) * x * E4;
                Jm(i,5) = -B(3) * x * E5;
            }
            break;
        }
        case 12:
        case 13:
        case 14: { // lanczos: b1 e^{-b2 x} + b3 e^{-b4 x} + b5 e^{-b6 x}
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double E2 = std::exp(-B(2) * x);
                const double E4 = std::exp(-B(4) * x);
                const double E6 = std::exp(-B(6) * x);
                Jm(i,1) = E2;
                Jm(i,2) = -B(1) * x * E2;
                Jm(i,3) = E4;
                Jm(i,4) = -B(3) * x * E4;
                Jm(i,5) = E6;
                Jm(i,6) = -B(5) * x * E6;
            }
            break;
        }
        case 26: { // thurber: cubic over cubic
            for (int i = 0; i < m; ++i) {
                const double x   = xd[i];
                const double x2  = x * x;          // x.^2 == x*x, verified
                // x.^3 is NOT (x*x)*x (1 ulp apart). pow is used to match
                // nist_models.cpp and MATLAB.
                const double x3  = std::pow(x, 3.0);
                const double num = B(1) + B(2) * x + B(3) * x2 + B(4) * x3;
                const double den = 1.0 + B(5) * x + B(6) * x2 + B(7) * x3;
                Jm(i,1) = 1.0 / den;
                Jm(i,2) = x   / den;
                Jm(i,3) = x2  / den;
                Jm(i,4) = x3  / den;
                Jm(i,5) = -num * x  / (den * den);
                Jm(i,6) = -num * x2 / (den * den);
                Jm(i,7) = -num * x3 / (den * den);
            }
            break;
        }
        case 10: { // hahn1: cubic over cubic — same as thurber
            for (int i = 0; i < m; ++i) {
                const double x   = xd[i];
                const double x2  = x * x;          // x.^2 == x*x, verified
                // x.^3 is NOT (x*x)*x (1 ulp apart). pow is used to match
                // nist_models.cpp and MATLAB.
                const double x3  = std::pow(x, 3.0);
                const double num = B(1) + B(2) * x + B(3) * x2 + B(4) * x3;
                const double den = 1.0 + B(5) * x + B(6) * x2 + B(7) * x3;
                Jm(i,1) = 1.0 / den;
                Jm(i,2) = x   / den;
                Jm(i,3) = x2  / den;
                Jm(i,4) = x3  / den;
                Jm(i,5) = -num * x  / (den * den);
                Jm(i,6) = -num * x2 / (den * den);
                Jm(i,7) = -num * x3 / (den * den);
            }
            break;
        }
        case 7:
        case 8:
        case 9: { // gauss1-3
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double E1 = std::exp(-B(2) * x);
                const double d2 = x - B(4);
                const double q2 = d2 * d2;
                const double E2 = std::exp(-q2 / (B(5) * B(5)));
                const double d3 = x - B(7);
                const double q3 = d3 * d3;
                const double E3 = std::exp(-q3 / (B(8) * B(8)));
                Jm(i,1) = E1;
                Jm(i,2) = -B(1) * x * E1;
                Jm(i,3) = E2;
                Jm(i,4) = B(3) * E2 * (2.0 * d2 / (B(5) * B(5)));
                Jm(i,5) = B(3) * E2 * (2.0 * q2 / (B(5) * B(5) * B(5)));
                Jm(i,6) = E3;
                Jm(i,7) = B(6) * E3 * (2.0 * d3 / (B(8) * B(8)));
                Jm(i,8) = B(6) * E3 * (2.0 * q3 / (B(8) * B(8) * B(8)));
            }
            break;
        }
        case 6: { // enso
            const double pi = 3.14159265358979323846;
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double th = 2.0 * pi * x / B(4);
                const double ph = 2.0 * pi * x / B(7);
                Jm(i,1) = 1.0;
                Jm(i,2) = std::cos(2.0 * pi * x / 12.0);
                Jm(i,3) = std::sin(2.0 * pi * x / 12.0);
                // d/db4 of (b5 cos th + b6 sin th), with dth/db4 = -2 pi x / b4^2
                Jm(i,4) = (B(5) * std::sin(th) - B(6) * std::cos(th)) *
                          (2.0 * pi * x / (B(4) * B(4)));
                Jm(i,5) = std::cos(th);
                Jm(i,6) = std::sin(th);
                Jm(i,7) = (B(8) * std::sin(ph) - B(9) * std::cos(ph)) *
                          (2.0 * pi * x / (B(7) * B(7)));
                Jm(i,8) = std::cos(ph);
                Jm(i,9) = std::sin(ph);
            }
            break;
        }
        default:
            for (int k = 0; k < m * n; ++k) J[k] = 0.0;
            break;
    }
}

}} // namespace nist::detail
