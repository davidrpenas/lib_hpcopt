/* Checks that the Gauss-Newton scale `fides.gn` applies is a PROPERTY OF THE
 * PROBLEM CLASS, declared once in a table, and not something inferred from
 * whatever point the search happened to start at.
 *
 * What this replaces. ls_gn_convention() used to take the first output_function
 * a fides.gn evaluation produced and classify the problem by the ratio
 * f / sum(r^2): ~1 meant f = sum(r^2) (alpha = 2), ~0.5 meant the Gaussian
 * negative log-likelihood (alpha = 1), and f^2 ~ sum(r^2) meant f = ||R||. The
 * verdict was then cached in a file-static for the life of the process.
 *
 * Three things were wrong with that:
 *
 *   1. THE RATIO IS NOT A CONSTANT OF THE PROBLEM. On PEtab the additive
 *      0.5*sum(log(2*pi*sigma^2)) term is small next to 0.5*sum(r^2) at a
 *      typical point -- ratio 0.50, classified correctly -- but it dominates
 *      near x = 0, where the ratio measures 1.27. A run whose first fides.gn
 *      evaluation landed there classified a HALF_SSQ problem as "unrecognised"
 *      and used alpha = 2 for the whole process: every Hessian twice too big.
 *
 *   2. THE FAILURE WAS CACHED. `cache` was written on the unrecognised path
 *      too, so one unlucky first point was never revisited, not even after the
 *      search moved into the region where the ratio is unambiguous.
 *
 *   3. IT GUESSED WHERE IT COULD HAVE KNOWN. The three conventions are a fact
 *      about the benchmark family -- AMIGO minimises sum(r^2), parPE/PEtab the
 *      Gaussian nllh, VEP the norm ||R|| -- fixed before the first evaluation,
 *      readable from exp->test.bench.type.
 *
 * So the mapping below is the specification, and a class that does not appear
 * in it has no residuals at all: GN_NONE, which the input module refuses
 * outright rather than papering over with a default alpha.
 *
 *   gcc -O0 -o t test_gn_convention.c ../src/method_module/ls_gn.c \
 *       -I../include -I../include/method_module -lm && ./t
 */
#include <stdio.h>
#include <string.h>
#include <ls_gn.h>

static int failures = 0;

static void ok(int cond, const char *what)
{
    printf("%-4s: %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

static const char *cname(int c)
{
    switch (c) {
    case GN_SSQ:      return "GN_SSQ";
    case GN_HALF_SSQ: return "GN_HALF_SSQ";
    case GN_NORM:     return "GN_NORM";
    case GN_NONE:     return "GN_NONE";
    default:          return "?";
    }
}

static void maps(const char *typebench, int expected)
{
    int got = ls_gn_convention(typebench);
    char msg[160];
    snprintf(msg, sizeof msg, "typebench '%s' -> %s (got %s)",
             typebench ? typebench : "(null)", cname(expected), cname(got));
    ok(got == expected, msg);
}

int main(void)
{
    /* 1. The five classes design D-F declares. The first three were measured
     *    (validation/test_amigo_integrity.py for AMIGO; job 9260294 for the
     *    parPE ratio; VEP's cost_function returns np.sqrt(...)); the NIST pair
     *    is phase 7 and its certified values are plain sums of squares. */
    maps("systemBiology_AMIGO", GN_SSQ);
    maps("systemBiology_PETAB", GN_HALF_SSQ);
    maps("pythonNLP",           GN_NORM);
    maps("nist",                GN_SSQ);
    maps("nist_suite",          GN_SSQ);

    /* 2. Everything else has no residual decomposition, so Gauss-Newton is not
     *    defined for it. Not "assume sum(r^2)": GN_NONE, so the caller can
     *    refuse instead of building a Hessian out of a Jacobian nobody
     *    provides. */
    maps("customized",          GN_NONE);
    maps("noiselessBBOB",       GN_NONE);
    maps("noiseBBOB",           GN_NONE);
    maps("noiselessBBOB_suite", GN_NONE);
    maps("noiseBBOB_suite",     GN_NONE);
    maps("matlabPE",            GN_NONE);
    maps("matlabNLP",           GN_NONE);
    maps("matlabMINLP",         GN_NONE);

    /* 3. An unknown or missing name is a GN_NONE too, never a guess. The empty
     *    string is what a <typebench> with nothing in it leaves behind, and the
     *    NULL is the defensive case: bench.type is set before any local solver
     *    exists, but this must not be a segfault if that ever changes. */
    maps("",                    GN_NONE);
    maps("systemBiology",       GN_NONE);   /* prefix of two real classes */
    maps("SYSTEMBIOLOGY_AMIGO", GN_NONE);   /* the comparison is exact */
    maps(NULL,                  GN_NONE);

    /* 4. The scale each convention asks dsyrk for. GN_NORM shares alpha = 1
     *    with GN_HALF_SSQ because the 1/||R|| factor needs the full gradient
     *    and is applied after the product. */
    ok(ls_gn_alpha(GN_SSQ)      == 2.0, "GN_SSQ scales J^T*J by 2");
    ok(ls_gn_alpha(GN_HALF_SSQ) == 1.0, "GN_HALF_SSQ scales J^T*J by 1");
    ok(ls_gn_alpha(GN_NORM)     == 1.0, "GN_NORM scales J^T*J by 1 before 1/||R||");

    /* 5. THE DEFECT ITSELF. The old classifier cached its first verdict in a
     *    file-static, so within one process the second problem class inherited
     *    the first one's alpha. Nothing here may depend on call order or on any
     *    evaluation: the same string must give the same answer whenever it is
     *    asked, and a different string must give ITS answer, not the previous
     *    one. */
    {
        int a1 = ls_gn_convention("systemBiology_AMIGO");
        int p  = ls_gn_convention("systemBiology_PETAB");
        int v  = ls_gn_convention("pythonNLP");
        int a2 = ls_gn_convention("systemBiology_AMIGO");

        ok(p == GN_HALF_SSQ,
           "PETAB is not contaminated by an earlier AMIGO lookup");
        ok(v == GN_NORM,
           "pythonNLP is not contaminated by the two earlier lookups");
        ok(a1 == a2 && a1 == GN_SSQ,
           "the answer for a class does not change with the call order");
    }

    /* 6. The name that goes into the log has to distinguish the four cases:
     *    the VEP smoke test reads that line to tell NORM from SSQ. */
    {
        int seen_equal = 0, i, j;
        const int all[4] = { GN_SSQ, GN_HALF_SSQ, GN_NORM, GN_NONE };
        for (i = 0; i < 4; i++) {
            if (ls_gn_convention_name(all[i]) == NULL) seen_equal++;
            for (j = i + 1; j < 4; j++)
                if (strcmp(ls_gn_convention_name(all[i]),
                           ls_gn_convention_name(all[j])) == 0) seen_equal++;
        }
        ok(seen_equal == 0, "the four conventions print four different names");
    }

    printf("\n%s (%d failure%s)\n", failures ? "FAILED" : "PASSED",
           failures, failures == 1 ? "" : "s");
    return failures != 0;
}
