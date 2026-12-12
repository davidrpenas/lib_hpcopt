#include "nist/nist.hpp"
#include "test_harness.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

// Validation layer 7: xbst must be a stationary point of the least-squares
// problem, not just a point that reproduces the certified SSR. At the minimum
// (with no active constraints — every xbst is in the interior of [lb,ub] for
// these 27 problems) the gradient
//   g_j = 2 * sum_i J[j*m+i] * R[i]
// must vanish.
//
// g_j cannot be compared with an absolute threshold, nor with itself in
// relative terms (that would need a division by g_j, which is what is being
// measured: a conceptual division by zero). g_j is a CANCELLING SUM: at the
// optimum, the terms J[j*m+i]*R[i] have both signs and nearly cancel. The
// magnitude that matters is not g_j but how much cancels relative to what
// there was to cancel, exactly the principle test_jacobian (scale per
// column) and test_jacobian_std (truly relative, not via
// CHECK_CLOSE_REL) use. Measured is
//   ratio_j = |g_j| / (2 * sum_i |J[j*m+i]| * |R[i]|)
// which is 0 for perfect cancellation and 1 when nothing cancels (all terms
// of the same sign, or a single term dominates).
//
// Measured (tools/probe_stationarity of the upstream port, run on 2026-08-04)
// for the 27 problems x their parameters: 26 problems give a largest ratio of
// 1.67e-05 (lanczos2, the tightest of the "normal" ones); the vast majority
// lie between 1e-8 and 1e-11. The threshold 1e-4 leaves a real margin: ~6x
// above the worst normal case (lanczos2) and 4+ orders of magnitude below
// lanczos1 (see below). It is not a threshold chosen to let a marginal case
// pass: the next tightest problem after lanczos2 (mgh10, 1.54e-06) already
// has a margin of 65x.
//
// lanczos1 (id 12) is excluded from the threshold, for a quantified reason
// identical in spirit to that of test_certified.cpp and test_jacobian_std.cpp
// for the same problem: its certified SSR is 1.4307868e-25, far below the
// double-precision floor for this computation (the best SSR that can be
// evaluated is ~3.98e-21, see test_certified.cpp). At that scale a residual
// R_i is not a quantity with a numerical meaning: it is rounding noise in the
// last bit of yhat_i (magnitude O(1)), uncorrelated with the sign of the
// columns of J. That is why g_j = 2*sum J*R does not cancel as at a true
// optimum: the ratio measured for lanczos1 is 0.15-0.99 (see the table), four
// to five orders of magnitude above any other problem. That is not a real
// violation of stationarity: it is the expected signature of working below
// the double-precision floor, and it shows quantitatively why the exclusion
// is justified rather than a convenience.
static bool needs_exclusion(int id) {
    return id == 12;  // lanczos1
}

TEST_MAIN_BEGIN()
    const double kThreshold = 1e-4;
    double worst_checked = 0.0;
    int worst_id = -1, worst_j = -1;

    for (int id = 1; id <= nist::kNumProblems; ++id) {
        nist::Problem p = nist::problem(id);
        const int n = p.dim, m = p.m;

        std::vector<double> R((std::size_t)m, 0.0);
        std::vector<double> J((std::size_t)m * n, 0.0);
        nist::residuals_jacobian(id, p.xbst, R.data(), J.data());

        double worst_this = 0.0;
        for (int j = 0; j < n; ++j) {
            double g = 0.0, denom = 0.0;
            for (int i = 0; i < m; ++i) {
                const double Jji = J[(std::size_t)j * m + i];
                g     += Jji * R[i];
                denom += std::fabs(Jji) * std::fabs(R[i]);
            }
            g *= 2.0;
            denom *= 2.0;
            const double ratio = (denom > 0.0) ? std::fabs(g) / denom : 0.0;

            std::printf("  id=%2d %-10s j=%d g=%.6e denom=%.6e ratio=%.6e\n",
                        id, p.name, j + 1, g, denom, ratio);

            if (ratio > worst_this) worst_this = ratio;

            if (!needs_exclusion(id)) {
                char what[96];
                std::snprintf(what, sizeof(what), "id=%d %s grad-ratio(%d)", id, p.name, j + 1);
                CHECK_TRUE(ratio <= kThreshold);
                if (ratio > worst_checked) { worst_checked = ratio; worst_id = id; worst_j = j + 1; }
            }
        }

        if (needs_exclusion(id))
            std::printf("  %-10s worst ratio = %.6e  (excluded: precision floor, see the comment)\n",
                        p.name, worst_this);
        else
            std::printf("  %-10s worst ratio = %.6e\n", p.name, worst_this);
    }

    std::printf("\nWorst case over the 26 problems evaluated: id=%d j=%d ratio=%.6e (threshold %.1e)\n",
                worst_id, worst_j, worst_checked, kThreshold);
TEST_MAIN_END("test_stationarity")
