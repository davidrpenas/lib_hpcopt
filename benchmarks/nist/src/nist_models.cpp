#include "nist_internal.hpp"

#include <cmath>

// Literal transcription of nist_model.m. The order of the cases and the form of
// the expressions mirror the original; B(i) reproduces the 1-based indexing.
//
// Ids: 1 bennett5, 2 chwirut1, 3 chwirut2, 4 danwood, 5 eckerle4, 6 enso,
//      7 gauss1, 8 gauss2, 9 gauss3, 10 hahn1, 11 kirby2, 12 lanczos1,
//      13 lanczos2, 14 lanczos3, 15 mgh09, 16 mgh10, 17 mgh17, 18 misra1a,
//      19 misra1b, 20 misra1c, 21 misra1d, 22 nelson, 23 rat42, 24 rat43,
//      25 roszman1, 26 thurber, 27 boxbod

namespace nist { namespace detail {

void model(int id, const double* b, const double* xd, int m, double* yhat) {
    auto B = [&](int i) { return b[i - 1]; };

    // ORDER OF THE CASES = the order of nist_model.m, case by case. The pairs
    // with an identical equation that MATLAB keeps as SEPARATE cases
    // (misra1a/boxbod, chwirut1/chwirut2) stay separate here too, with the body
    // duplicated and in its original position. Only lanczos1-3 and gauss1-3 are
    // grouped, the only ones MATLAB groups with `case {...}`. The duplication is
    // deliberate: it exists in the original, and it lets the two switches be
    // read side by side.
    switch (id) {
        case 18: { // misra1a — b(1).*(1 - exp(-b(2).*x))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * (1.0 - std::exp(-B(2) * x));
            }
            break;
        }
        case 19: { // misra1b — b(1).*(1 - 1./((1 + b(2).*x./2).^2))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double u = 1.0 + B(2) * x / 2.0;
                yhat[i] = B(1) * (1.0 - 1.0 / (u * u));
            }
            break;
        }
        case 20: { // misra1c — b(1).*(1 - 1./sqrt(1 + 2.*b(2).*x))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * (1.0 - 1.0 / std::sqrt(1.0 + 2.0 * B(2) * x));
            }
            break;
        }
        case 21: { // misra1d — b(1).*b(2).*x ./ (1 + b(2).*x)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * B(2) * x / (1.0 + B(2) * x);
            }
            break;
        }
        case 4: { // danwood — b(1).*(x.^b(2))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * std::pow(x, B(2));
            }
            break;
        }
        // boxbod — same equation as misra1a; separate cases in MATLAB (nist_model.m:20-21 and 30-31).
        case 27: { // boxbod
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * (1.0 - std::exp(-B(2) * x));
            }
            break;
        }
        case 2: { // chwirut1 — exp(-b(1).*x) ./ (b(2) + b(3).*x)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = std::exp(-B(1) * x) / (B(2) + B(3) * x);
            }
            break;
        }
        // chwirut2 — same equation as chwirut1; separate cases in MATLAB.
        case 3: { // chwirut2
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = std::exp(-B(1) * x) / (B(2) + B(3) * x);
            }
            break;
        }
        case 23: { // rat42 — b(1) ./ (1 + exp(b(2) - b(3).*x))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) / (1.0 + std::exp(B(2) - B(3) * x));
            }
            break;
        }
        case 16: { // mgh10 — b(1).*exp(b(2)./(x + b(3)))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * std::exp(B(2) / (x + B(3)));
            }
            break;
        }
        case 22: { // nelson — b(1) - b(2).*x1.*exp(-b(3).*x2); x is m x 2
            const double* x1 = xd;
            const double* x2 = xd + m;      // column-major
            for (int i = 0; i < m; ++i)
                yhat[i] = B(1) - B(2) * x1[i] * std::exp(-B(3) * x2[i]);
            break;
        }
        case 1: { // bennett5 — b(1).*((b(2) + x).^(-1./b(3)))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * std::pow(B(2) + x, -1.0 / B(3));
            }
            break;
        }
        case 5: { // eckerle4 — (b(1)./b(2)).*exp(-((x - b(3)).^2)./(2.*b(2).^2))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double d = x - B(3);
                yhat[i] = (B(1) / B(2)) *
                          std::exp(-(d * d) / (2.0 * B(2) * B(2)));
            }
            break;
        }
        case 24: { // rat43 — b(1) ./ ((1 + exp(b(2) - b(3).*x)).^(1./b(4)))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                const double d = 1.0 + std::exp(B(2) - B(3) * x);
                yhat[i] = B(1) / std::pow(d, 1.0 / B(4));
            }
            break;
        }
        case 15: { // mgh09 — b(1).*(x.^2 + x.*b(2)) ./ (x.^2 + x.*b(3) + b(4))
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * (x * x + x * B(2)) /
                          (x * x + x * B(3) + B(4));
            }
            break;
        }
        case 25: { // roszman1 — b(1) - b(2).*x - (1/pi).*atan(b(3)./(x - b(4)))
            const double pi = 3.14159265358979323846;
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) - B(2) * x -
                          (1.0 / pi) * std::atan(B(3) / (x - B(4)));
            }
            break;
        }
        case 11: { // kirby2 — (b1 + b2 x + b3 x^2) ./ (1 + b4 x + b5 x^2)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = (B(1) + B(2) * x + B(3) * x * x) /
                          (1.0 + B(4) * x + B(5) * x * x);
            }
            break;
        }
        case 17: { // mgh17 — b1 + b2 exp(-b4 x) + b3 exp(-b5 x)
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) + B(2) * std::exp(-B(4) * x) +
                                 B(3) * std::exp(-B(5) * x);
            }
            break;
        }
        case 12:   // lanczos1
        case 13:   // lanczos2
        case 14: { // lanczos3 — b1 e^{-b2 x} + b3 e^{-b4 x} + b5 e^{-b6 x}
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) * std::exp(-B(2) * x) +
                          B(3) * std::exp(-B(4) * x) +
                          B(5) * std::exp(-B(6) * x);
            }
            break;
        }
        case 26: { // thurber — (b1+b2x+b3x^2+b4x^3)/(1+b5x+b6x^2+b7x^3)
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double x2 = x * x;          // x.^2 == x*x, verified
                // x.^3 is NOT (x*x)*x: they differ by 1 ulp at 13 of thurber's
                // 37 points. MATLAB writes x.^3, so the literal translation is
                // pow, not the chained product. That 1-ulp difference in yhat
                // grew to 1e-10 relative in R, which at the good points is a
                // subtraction that nearly cancels.
                const double x3 = std::pow(x, 3.0);
                yhat[i] = (B(1) + B(2) * x + B(3) * x2 + B(4) * x3) /
                          (1.0 + B(5) * x + B(6) * x2 + B(7) * x3);
            }
            break;
        }
        case 10: { // hahn1 — (b1+b2x+b3x^2+b4x^3)/(1+b5x+b6x^2+b7x^3)
            // Same equation as thurber; separate cases in MATLAB
            // (nist_model.m:63-68). The duplication is reproduced.
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double x2 = x * x;          // x.^2 == x*x, verified
                // x.^3 is NOT (x*x)*x: they differ by 1 ulp at 13 of thurber's
                // 37 points. MATLAB writes x.^3, so the literal translation is
                // pow, not the chained product. That 1-ulp difference in yhat
                // grew to 1e-10 relative in R, which at the good points is a
                // subtraction that nearly cancels.
                const double x3 = std::pow(x, 3.0);
                yhat[i] = (B(1) + B(2) * x + B(3) * x2 + B(4) * x3) /
                          (1.0 + B(5) * x + B(6) * x2 + B(7) * x3);
            }
            break;
        }
        case 7:   // gauss1
        case 8:   // gauss2
        case 9: { // gauss3
            for (int i = 0; i < m; ++i) {
                const double x  = xd[i];
                const double d2 = x - B(4);
                const double d3 = x - B(7);
                yhat[i] = B(1) * std::exp(-B(2) * x) +
                          B(3) * std::exp(-(d2 * d2) / (B(5) * B(5))) +
                          B(6) * std::exp(-(d3 * d3) / (B(8) * B(8)));
            }
            break;
        }
        case 6: { // enso
            const double pi = 3.14159265358979323846;
            for (int i = 0; i < m; ++i) {
                const double x = xd[i];
                yhat[i] = B(1) +
                          B(2) * std::cos(2.0 * pi * x / 12.0) +
                          B(3) * std::sin(2.0 * pi * x / 12.0) +
                          B(5) * std::cos(2.0 * pi * x / B(4)) +
                          B(6) * std::sin(2.0 * pi * x / B(4)) +
                          B(8) * std::cos(2.0 * pi * x / B(7)) +
                          B(9) * std::sin(2.0 * pi * x / B(7));
            }
            break;
        }
        default:
            for (int i = 0; i < m; ++i) yhat[i] = 0.0;
            break;
    }
}

}} // namespace nist::detail
