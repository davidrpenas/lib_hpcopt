#include "nist/nist.hpp"
#include "golden_reader.hpp"
#include "test_harness.hpp"

#include <cmath>
#include <cstdlib>
#include <set>
#include <vector>

// The ids covered are passed in the environment variable NIST_GOLDEN_IDS
// ("all" for all of them), so groups can be switched on one at a time.
static std::set<int> ids_to_check() {
    const char* env = std::getenv("NIST_GOLDEN_IDS");
    std::set<int> s;
    if (!env || std::string(env) == "all") {
        for (int i = 1; i <= nist::kNumProblems; ++i) s.insert(i);
        return s;
    }
    std::string e(env);
    std::size_t pos = 0;
    while (pos <= e.size()) {
        std::size_t c = e.find(',', pos);
        std::string tok = e.substr(pos, c == std::string::npos ? std::string::npos : c - pos);
        if (!tok.empty()) s.insert(std::atoi(tok.c_str()));
        if (c == std::string::npos) break;
        pos = c + 1;
    }
    return s;
}

TEST_MAIN_BEGIN()
    const std::set<int> ids = ids_to_check();
    std::vector<golden::Row> rows = golden::load(NIST_GOLDEN_PATH);
    CHECK_TRUE(!rows.empty());

    // An empty set would make the loop skip every row and the test pass green
    // without checking anything. This test is the only check that needs no
    // MATLAB, so an empty filter is a failure, not a no-op.
    CHECK_TRUE(!ids.empty());

    std::set<int> seen;
    for (const golden::Row& r : rows) {
        if (ids.find(r.id) == ids.end()) continue;
        seen.insert(r.id);

        // Mode 1
        const double f1 = nist::ssr(r.id, r.b.data());
        // Mode 2
        std::vector<double> R((std::size_t)r.m, 0.0);
        const double f2 = nist::ssr_residuals(r.id, r.b.data(), R.data());

        // The two modes must agree bit for bit.
        CHECK_TRUE(f1 == f2);

        // Mode 3: the R it returns must agree bit for bit with mode 2's (an
        // acceptance criterion of the port). The Jacobian is not compared
        // here; test_jacobian and test_jacobian_std cover it.
        std::vector<double> R3((std::size_t)r.m, 0.0);
        std::vector<double> J3((std::size_t)r.m * (std::size_t)r.dim, 0.0);
        nist::residuals_jacobian(r.id, r.b.data(), R3.data(), J3.data());
        for (int i = 0; i < r.m; ++i) CHECK_TRUE(R3[i] == R[i]);

        char what[128];
        std::snprintf(what, sizeof(what), "id=%d kind=%d idx=%d ssr", r.id, r.kind, r.idx);
        if (std::fabs(r.ssr) < 1e-15)
            CHECK_CLOSE_ABS(f2, r.ssr, 1e-15, what);
        else
            CHECK_CLOSE_REL(f2, r.ssr, 1e-12, what);

        for (int i = 0; i < r.m; ++i) {
            std::snprintf(what, sizeof(what), "id=%d kind=%d idx=%d R[%d]",
                          r.id, r.kind, r.idx, i);
            if (std::fabs(r.R[i]) < 1e-15)
                CHECK_CLOSE_ABS(R[i], r.R[i], 1e-15, what);
            else
                CHECK_CLOSE_REL(R[i], r.R[i], 1e-12, what);
        }
    }

    for (int id : ids) {
        if (seen.find(id) == seen.end()) {
            std::printf("FAIL: id %d was requested but is not in the golden file\n", id);
            ++::nist_test::g_failures;
        }
    }
TEST_MAIN_END("test_golden")
