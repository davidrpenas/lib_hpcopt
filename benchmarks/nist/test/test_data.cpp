#include "nist/nist.hpp"
#include "nist_data.hpp"
#include "test_harness.hpp"

#include <cstring>

using nist::detail::kProblems;

TEST_MAIN_BEGIN()
    // Order and identity: the ids 1..27 must follow the order of the JSON.
    const char* expected[27] = {
        "bennett5","chwirut1","chwirut2","danwood","eckerle4","enso",
        "gauss1","gauss2","gauss3","hahn1","kirby2","lanczos1","lanczos2",
        "lanczos3","mgh09","mgh10","mgh17","misra1a","misra1b","misra1c",
        "misra1d","nelson","rat42","rat43","roszman1","thurber","boxbod"};

    for (int k = 0; k < nist::kNumProblems; ++k) {
        CHECK_TRUE(std::strcmp(kProblems[k].name, expected[k]) == 0);
        CHECK_TRUE(kProblems[k].dim >= 2 && kProblems[k].dim <= 9);
        CHECK_TRUE(kProblems[k].m >= 6);
        CHECK_TRUE(kProblems[k].n_predictors == 1 || kProblems[k].n_predictors == 2);

        // Consistent bounds, and anchors inside the box.
        for (int j = 0; j < kProblems[k].dim; ++j) {
            CHECK_TRUE(kProblems[k].lb[j] < kProblems[k].ub[j]);
            CHECK_TRUE(kProblems[k].xbst[j] >= kProblems[k].lb[j]);
            CHECK_TRUE(kProblems[k].xbst[j] <= kProblems[k].ub[j]);
        }
        CHECK_TRUE(kProblems[k].fbst >= 0.0);
    }

    // nelson is the only one with 2 predictors.
    CHECK_TRUE(kProblems[21].n_predictors == 2);
    for (int k = 0; k < 27; ++k)
        if (k != 21) CHECK_TRUE(kProblems[k].n_predictors == 1);
TEST_MAIN_END("test_data")
