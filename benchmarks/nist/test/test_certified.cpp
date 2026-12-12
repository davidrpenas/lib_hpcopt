#include "nist/nist.hpp"
#include "test_harness.hpp"

#include <cmath>
#include <cstdio>

// Validation layer 1: ssr(xbst) ~ fbst for the 27.
//
// On the two tolerances, because they are easy to read backwards:
//
// CHECK_CLOSE_REL uses denom = max(|want|, 1.0) — MEIGO's convention
// (TestNISTBenchmark.m: rel_err = (ssr - fbst) / max(1, abs(fbst))). For the
// 9 problems with a certified SSR below 1, that turns the "relative" check of
// 1e-9 into an ABSOLUTE check of 1e-9.
//
// That is why the group with the absolute tolerance 1e-18 is NOT a relaxation
// for fragile problems: it is a TIGHTENING by nine orders of magnitude,
// applied where the certified SSR is so small that the standard check would
// be almost empty. Measured errors: lanczos1 3.98e-21, lanczos2 9.47e-22,
// lanczos3 4.22e-19 — all three pass 1e-18. Taking them out of the group
// would weaken the test, not fix it.
//
// mgh17 (certified SSR 5.46e-05) was taken out of the group on 2026-08-02 for
// the opposite reason: its error is 1.7e-16 and cannot meet 1e-18, because at
// that magnitude it would need more precision than double arithmetic gives
// for this computation. The standard check is the one that applies to it.
//
// The strict point-by-point check of these problems is not here but in
// layer 2 (test_golden), which compares the SSR and the m residuals at 223
// points per problem with tolerance 1e-12.
static bool needs_absolute(int id) {
    return id == 12 || id == 13 || id == 14;  // lanczos1-3
}

TEST_MAIN_BEGIN()
    for (int id = 1; id <= nist::kNumProblems; ++id) {
        nist::Problem p = nist::problem(id);
        const double f = nist::ssr(id, p.xbst);

        char what[96];
        std::snprintf(what, sizeof(what), "id=%d %s ssr(xbst)", id, p.name);

        if (needs_absolute(id))
            CHECK_CLOSE_ABS(f, p.fbst, 1e-18, what);
        else
            CHECK_CLOSE_REL(f, p.fbst, 1e-9, what);

        std::printf("  %-10s ssr=%.10e cert=%.10e\n", p.name, f, p.fbst);
    }
TEST_MAIN_END("test_certified")
