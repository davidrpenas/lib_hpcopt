#include "nist/nist.hpp"
#include "nist_data.hpp"
#include "test_harness.hpp"

#include <cmath>
#include <cstdio>
#include <utility>   // std::swap
#include <vector>

using nist::detail::kProblems;

// sd_j = sqrt( (SSR/(m-n)) * [ (J^T J)^-1 ]_jj ) at xbst must reproduce
// certified_std. Checked on 2026-07-30 with a numerical Jacobian: 26/27 between
// 5e-10 and 5e-6.
//
// lanczos1 (id 12) is excluded for a quantified reason: its certified SSR is
// 1.4307868e-25, but the best value that can be evaluated in double precision is
// 3.9833188e-21. As sd is the square root of the covariance, the expected error is
// sqrt(3.9833188e-21/1.4307868e-25) - 1 = 165.85, and 165.9 is measured.

// Inversion by Gauss-Jordan elimination with partial pivoting. n <= 9.
static bool invert(std::vector<double>& A, int n) {
    std::vector<double> inv((std::size_t)n * n, 0.0);
    for (int i = 0; i < n; ++i) inv[(std::size_t)i * n + i] = 1.0;

    for (int col = 0; col < n; ++col) {
        int piv = col;
        double best = std::fabs(A[(std::size_t)col * n + col]);
        for (int r = col + 1; r < n; ++r) {
            const double v = std::fabs(A[(std::size_t)col * n + r]);
            if (v > best) { best = v; piv = r; }
        }
        if (best == 0.0) return false;
        if (piv != col) {
            for (int c = 0; c < n; ++c) {
                std::swap(A[(std::size_t)c * n + col],   A[(std::size_t)c * n + piv]);
                std::swap(inv[(std::size_t)c * n + col], inv[(std::size_t)c * n + piv]);
            }
        }
        const double d = A[(std::size_t)col * n + col];
        for (int c = 0; c < n; ++c) {
            A[(std::size_t)c * n + col]   /= d;
            inv[(std::size_t)c * n + col] /= d;
        }
        for (int r = 0; r < n; ++r) {
            if (r == col) continue;
            const double f = A[(std::size_t)col * n + r];
            if (f == 0.0) continue;
            for (int c = 0; c < n; ++c) {
                A[(std::size_t)c * n + r]   -= f * A[(std::size_t)c * n + col];
                inv[(std::size_t)c * n + r] -= f * inv[(std::size_t)c * n + col];
            }
        }
    }
    A.swap(inv);
    return true;
}

TEST_MAIN_BEGIN()
    for (int id = 1; id <= nist::kNumProblems; ++id) {
        if (id == 12) {                     // lanczos1: see the comment above
            std::printf("  lanczos1: excluded (precision floor, factor 166)\n");
            continue;
        }
        nist::Problem p = nist::problem(id);
        const int n = p.dim, m = p.m;

        std::vector<double> R((std::size_t)m, 0.0);
        std::vector<double> J((std::size_t)m * n, 0.0);
        nist::residuals_jacobian(id, p.xbst, R.data(), J.data());

        double ssr = 0.0;
        for (int i = 0; i < m; ++i) ssr += R[i] * R[i];
        const double s2 = ssr / double(m - n);

        // JtJ in column-major n x n
        std::vector<double> JtJ((std::size_t)n * n, 0.0);
        for (int a = 0; a < n; ++a)
            for (int c = 0; c < n; ++c) {
                double s = 0.0;
                for (int i = 0; i < m; ++i)
                    s += J[(std::size_t)a * m + i] * J[(std::size_t)c * m + i];
                JtJ[(std::size_t)c * n + a] = s;
            }

        CHECK_TRUE(invert(JtJ, n));

        double worst = 0.0;
        for (int j = 0; j < n; ++j) {
            const double sd  = std::sqrt(s2 * JtJ[(std::size_t)j * n + j]);
            const double ref = kProblems[id - 1].certified_std[j];
            // A truly relative comparison: CHECK_CLOSE_REL uses
            // denom = max(|ref|,1.0), and almost every certified_std is < 1,
            // so it would degrade to an absolute 1e-4 — and for 12/114 columns
            // that tolerance exceeds the reference value itself, letting a
            // zeroed column of the Jacobian pass. The relative error is computed
            // by hand so that the tolerance really is relative.
            const double rel = std::fabs(sd - ref) / std::fabs(ref);
            if (!(rel <= 1e-4)) {
                std::printf("  id=%d %s sd(%d): sd=%.17g ref=%.17g rel=%.3e > 1e-4\n",
                            id, p.name, j + 1, sd, ref, rel);
            }
            CHECK_TRUE(rel <= 1e-4);
            if (rel > worst) worst = rel;
        }
        std::printf("  %-10s worst rel err sd = %.3e\n", p.name, worst);
    }
TEST_MAIN_END("test_jacobian_std")
