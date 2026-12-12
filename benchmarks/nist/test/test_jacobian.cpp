#include "nist/nist.hpp"
#include "test_harness.hpp"

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <set>
#include <string>
#include <vector>

// A reader of its own: the format of the Jacobian golden file differs from the SSR one.
struct JacRow {
    int id, kind, dim, m;
    std::vector<double> b, J;
};

static std::vector<JacRow> load_jac(const char* path) {
    std::vector<JacRow> rows;
    std::FILE* f = std::fopen(path, "r");
    if (!f) { std::printf("FATAL: cannot open %s\n", path); std::exit(2); }
    std::string line;
    int ch;
    while (true) {
        line.clear();
        while ((ch = std::fgetc(f)) != EOF && ch != '\n') line.push_back((char)ch);
        if (line.empty() && ch == EOF) break;
        if (line.empty()) continue;
        std::vector<double> v;
        std::size_t pos = 0;
        while (pos <= line.size()) {
            std::size_t c = line.find(',', pos);
            std::string tok = line.substr(pos, c == std::string::npos
                                                   ? std::string::npos : c - pos);
            if (!tok.empty()) v.push_back(std::strtod(tok.c_str(), nullptr));
            if (c == std::string::npos) break;
            pos = c + 1;
        }
        JacRow r;
        r.id = (int)v[0]; r.kind = (int)v[1]; r.dim = (int)v[2]; r.m = (int)v[3];
        for (int j = 0; j < r.dim; ++j) r.b.push_back(v[4 + j]);
        for (int k = 0; k < r.m * r.dim; ++k) r.J.push_back(v[4 + r.dim + k]);
        rows.push_back(std::move(r));
        if (ch == EOF) break;
    }
    std::fclose(f);
    return rows;
}

// This suite compares the analytic C++ Jacobian with a golden file made in
// MATLAB by complex-step differentiation (tools/gen_golden_jac.m of the
// upstream port): J_j = Im(f(b + i*h*e_j)) / h, h = 1e-100. Unlike a finite
// difference, the complex step does not subtract two evaluations of f -- it
// takes the imaginary part of a single evaluation -- so there is neither
// catastrophic cancellation nor a step trade-off. The error measured against
// the analytic Jacobian is at most 5.8e-15 over the 27 problems x 3 points,
// which leaves room for a tolerance of 1e-12 with no exceptions: the cell
// that used to need a tolerance of 1e-3 (mgh17, kind=2, J(2,5), cancellation
// against a baseline of ~50 in finite differences) now passes like any other.
//
// This also closes the blind spot of layer 6 (test_jacobian_std): that layer
// rebuilds sd = sqrt(s^2 * (J^T J)^-1) and is BLIND to a sign flip of a
// whole column of the Jacobian, because (D*J^T*J*D)^-1 = D*(J^T*J)^-1*D with
// D diagonal +-1, and D_jj^2 = 1 leaves the diagonal unchanged. This suite
// compares the Jacobian entry by entry with an independent reference, so a
// sign flipped in a whole column is caught here even though certified_std
// does not see it. The two layers complement each other; they are not
// redundant.

static std::set<int> ids_to_check() {
    const char* env = std::getenv("NIST_JAC_IDS");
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
    std::vector<JacRow> rows = load_jac(NIST_JAC_PATH);
    CHECK_TRUE(!rows.empty());

    for (const JacRow& r : rows) {
        if (ids.find(r.id) == ids.end()) continue;

        std::vector<double> R((std::size_t)r.m, 0.0);
        std::vector<double> J((std::size_t)(r.m * r.dim), 0.0);
        nist::residuals_jacobian(r.id, r.b.data(), R.data(), J.data());

        // Scale per column, so that the relative tolerance makes sense in
        // columns whose entries are all small.
        for (int j = 0; j < r.dim; ++j) {
            double scale = 0.0;
            for (int i = 0; i < r.m; ++i) {
                const double a = std::fabs(r.J[(std::size_t)j * r.m + i]);
                if (a > scale) scale = a;
            }
            if (scale < 1e-30) scale = 1.0;

            for (int i = 0; i < r.m; ++i) {
                const std::size_t k = (std::size_t)j * r.m + i;
                char what[128];
                std::snprintf(what, sizeof(what),
                              "id=%d kind=%d J(%d,%d)", r.id, r.kind, i + 1, j + 1);
                // Tolerance 1e-12: the complex-step golden file has a measured
                // largest relative error of 5.8e-15 against the analytic
                // Jacobian, so 1e-12 leaves ~3 orders of magnitude of margin
                // with no per-entry exceptions.
                const double tol = 1e-12;
                CHECK_CLOSE_ABS(J[k], r.J[k], tol * scale, what);
            }
        }
    }
TEST_MAIN_END("test_jacobian")
