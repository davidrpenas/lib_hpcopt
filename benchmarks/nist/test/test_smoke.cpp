#include "nist/nist.hpp"
#include "test_harness.hpp"

TEST_MAIN_BEGIN()
    CHECK_TRUE(nist::kNumProblems == 27);
    // Minimal smoke test: problem() is implemented; this only confirms that
    // the library links and that id=1 loads with its basic fields set.
    nist::Problem p = nist::problem(1);
    CHECK_TRUE(p.id == 1);
TEST_MAIN_END("test_smoke")
