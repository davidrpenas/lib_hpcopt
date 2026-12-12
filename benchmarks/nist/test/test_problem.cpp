#include "nist/nist.hpp"
#include "test_harness.hpp"

#include <cstring>

TEST_MAIN_BEGIN()
    nist::Problem p = nist::problem(18);          // misra1a
    CHECK_TRUE(p.id == 18);
    CHECK_TRUE(std::strcmp(p.name, "misra1a") == 0);
    CHECK_TRUE(p.dim == 2);
    CHECK_TRUE(p.m == 14);
    CHECK_TRUE(p.n_predictors == 1);
    CHECK_CLOSE_REL(p.fbst, 0.12455138894, 1e-15, "misra1a fbst");
    CHECK_CLOSE_REL(p.xbst[0], 238.94212918, 1e-15, "misra1a xbst(1)");

    // Bounds of the caller's replace the derived ones.
    const double my_lb[2] = {-1.0, -2.0};
    const double my_ub[2] = { 3.0,  4.0};
    nist::Problem q = nist::problem(18, my_lb, my_ub);
    CHECK_TRUE(q.lb[0] == -1.0 && q.ub[1] == 4.0);
    CHECK_TRUE(q.xbst[0] == p.xbst[0]);           // the rest does not change

    // Invalid ids.
    bool threw_low = false, threw_high = false, threw_zero = false;
    try { nist::problem(0);  } catch (const std::out_of_range&) { threw_zero = true; }
    try { nist::problem(-1); } catch (const std::out_of_range&) { threw_low  = true; }
    try { nist::problem(28); } catch (const std::out_of_range&) { threw_high = true; }
    CHECK_TRUE(threw_zero);
    CHECK_TRUE(threw_low);
    CHECK_TRUE(threw_high);
TEST_MAIN_END("test_problem")
