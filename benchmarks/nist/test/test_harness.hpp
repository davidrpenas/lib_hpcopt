#ifndef NIST_TEST_HARNESS_HPP
#define NIST_TEST_HARNESS_HPP

#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace nist_test {
inline int g_failures = 0;
inline int g_checks   = 0;

inline void check_true(bool cond, const char* expr, const char* file, int line) {
    ++g_checks;
    if (!cond) {
        ++g_failures;
        std::printf("FAIL %s:%d  %s\n", file, line, expr);
    }
}

inline void check_close_rel(double got, double want, double tol,
                            const char* what, const char* file, int line) {
    ++g_checks;
    const double denom = std::fabs(want) > 1.0 ? std::fabs(want) : 1.0;
    const double rel   = std::fabs(got - want) / denom;
    if (!(rel <= tol)) {
        ++g_failures;
        std::printf("FAIL %s:%d  %s: got %.17g want %.17g rel %.3e > %.3e\n",
                    file, line, what, got, want, rel, tol);
    }
}

inline void check_close_abs(double got, double want, double tol,
                            const char* what, const char* file, int line) {
    ++g_checks;
    const double d = std::fabs(got - want);
    if (!(d <= tol)) {
        ++g_failures;
        std::printf("FAIL %s:%d  %s: got %.17g want %.17g abs %.3e > %.3e\n",
                    file, line, what, got, want, d, tol);
    }
}
} // namespace nist_test

#define CHECK_TRUE(c)                  ::nist_test::check_true((c), #c, __FILE__, __LINE__)
#define CHECK_CLOSE_REL(g,w,t,what)    ::nist_test::check_close_rel((g),(w),(t),(what),__FILE__,__LINE__)
#define CHECK_CLOSE_ABS(g,w,t,what)    ::nist_test::check_close_abs((g),(w),(t),(what),__FILE__,__LINE__)

#define TEST_MAIN_BEGIN() int main() {
#define TEST_MAIN_END(name)                                                    \
    std::printf("%s: %d checks, %d failures\n", (name),                        \
                ::nist_test::g_checks, ::nist_test::g_failures);               \
    return ::nist_test::g_failures == 0 ? 0 : 1;                               \
    }

#endif
