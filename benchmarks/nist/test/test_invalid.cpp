#include "nist/nist.hpp"
#include "golden_reader.hpp"
#include "test_harness.hpp"

#include <cmath>
#include <cstdio>
#include <vector>

// The port's risk R1: MATLAB goes complex where C++ gives NaN. Both should
// fall into the same guard (1e300 / 1e150), but the case where sum(R.^2)
// becomes real and finite again in MATLAB cannot be ruled out by reasoning.
// This test measures it: the golden file records what MATLAB really does.

TEST_MAIN_BEGIN()
    std::vector<golden::Row> rows = golden::load(NIST_GOLDEN_PATH);
    int patho = 0, guarded = 0;
    bool have_guarded_row = false;
    golden::Row guarded_row;

    for (const golden::Row& r : rows) {
        if (r.kind != 5) continue;      // pathological points only
        ++patho;

        std::vector<double> R((std::size_t)r.m, 0.0);
        const double f = nist::ssr_residuals(r.id, r.b.data(), R.data());

        char what[128];
        std::snprintf(what, sizeof(what), "id=%d patho idx=%d ssr", r.id, r.idx);

        if (r.ssr == 1e300) {
            ++guarded;
            // MATLAB fired the guard: C++ must do exactly the same.
            CHECK_TRUE(f == 1e300);
            for (int i = 0; i < r.m; ++i) CHECK_TRUE(R[i] == 1e150);
            if (!have_guarded_row) { have_guarded_row = true; guarded_row = r; }
        } else {
            // MATLAB returned a normal value: so must C++, and they must agree.
            CHECK_TRUE(std::isfinite(f));
            if (std::fabs(r.ssr) < 1e-15)
                CHECK_CLOSE_ABS(f, r.ssr, 1e-15, what);
            else
                CHECK_CLOSE_REL(f, r.ssr, 1e-12, what);
        }
    }

    std::printf("  pathological: %d, guarded in MATLAB: %d\n", patho, guarded);
    CHECK_TRUE(patho == 540);       // 27 problems x 20 points
    // A regenerated golden file that lost its coverage of the guard would let
    // this suite pass green without ever measuring the risk R1.
    CHECK_TRUE(guarded > 0);

    // Mode 3 with the guard: residuals_jacobian calls ssr_residuals (which
    // replaces R by the sentinel 1e150 when the guard fires) and then
    // model_jacobian, which has no guard of its own and would give NaN in the
    // 462 entries of bennett5's Jacobian at such a point. The port's choice
    // (see the comment in nist.cpp/nist.hpp): the whole Jacobian is set to
    // zero when the guard fires. Checked on a real pathological point of the
    // golden file whose ssr == 1e300.
    CHECK_TRUE(have_guarded_row);
    if (have_guarded_row) {
        const golden::Row& r = guarded_row;
        std::vector<double> R((std::size_t)r.m, 0.0);
        std::vector<double> J((std::size_t)r.m * (std::size_t)r.dim, 0.0);
        nist::residuals_jacobian(r.id, r.b.data(), R.data(), J.data());
        for (int i = 0; i < r.m; ++i) CHECK_TRUE(R[i] == 1e150);
        for (std::size_t k = 0; k < J.size(); ++k) CHECK_TRUE(J[k] == 0.0);
    }
TEST_MAIN_END("test_invalid")
