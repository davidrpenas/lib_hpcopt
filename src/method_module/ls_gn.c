/* The cost convention of each problem class, and the Gauss-Newton scale that
 * follows from it.
 *
 * The Gauss-Newton Hessian is NOT always 2*J^T*J: that only holds when the
 * function being minimised is f = sum(r^2). The benchmark families in this tree
 * use three different conventions, established by measurement, not by
 * assumption:
 *
 *   systemBiology_AMIGO   f = sum(r^2)              -> hess = 2*J^T*J
 *       (validation/test_amigo_integrity.py checks `cost == ||R||^2` on nfkb,
 *        B2, B3, B4, B5 and B6)
 *   systemBiology_PETAB   f = 0.5*sum(r^2) + const  -> hess = J^T*J
 *       (Gaussian negative log-likelihood; measured across the 5 parPE versions
 *        in job 9260294: the ratio f/sum(r^2) came out between 0.4998 and
 *        0.5114, and the constant is the 0.5*sum(log(2*pi*sigma^2)) term)
 *   pythonNLP (VEP)       f = ||R||                 -> hess = (J^TJ-gg^T)/||R||
 *       (cost_function returns np.sqrt(np.sum(...)), i.e. an RMSE)
 *   nist / nist_suite     f = sum(r^2)              -> hess = 2*J^T*J
 *       (the NIST StRD certified values are residual sums of squares; phase 7)
 *
 * Anything else -- customized, the four BBOB classes, the matlab families --
 * exposes no residual decomposition at all. There is no Gauss-Newton Hessian to
 * scale, so the answer is GN_NONE and the input module refuses `fides.gn` for
 * those classes (ERROR[47]) instead of letting a run proceed on an invented
 * alpha.
 *
 * WHY THIS IS A TABLE AND NOT A MEASUREMENT. Until this file existed, the
 * convention was inferred at run time from the FIRST fides.gn evaluation, by
 * classifying the ratio f/sum(r^2) into three windows, and the verdict -- the
 * "unrecognised" one included -- was cached in a file-static for the life of
 * the process. That ratio is not a constant of the problem: on PEtab the
 * additive normalisation term is negligible next to 0.5*sum(r^2) at a typical
 * point (ratio 0.50, classified right) but dominates near x = 0, where it
 * measures 1.27 and falls outside every window. A run whose first local search
 * started there ran with alpha = 2 on a HALF_SSQ problem -- every Hessian twice
 * too big -- and, because the miss was cached, never reconsidered. The class of
 * the problem is known before the first evaluation; it does not need guessing.
 *
 * The run-time ratio check (ls_check_convenio_residuos in localsolvers.c) stays
 * where it is, but only as a WARNING: it catches an AMIGO model configured with
 * PEcost_type = llk, where the cost and the residuals genuinely disagree. It is
 * not, and must not become, the source of alpha.
 */
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <float.h>
#include <ls_gn.h>

static const struct {
    const char *typebench;
    int         convention;
} ls_gn_table[] = {
    { "systemBiology_AMIGO", GN_SSQ      },
    { "systemBiology_PETAB", GN_HALF_SSQ },
    { "pythonNLP",           GN_NORM     },
    /* Phase 7. Listed now so that the family arrives with its convention
     * declared instead of falling into the GN_NONE default and being refused. */
    { "nist",                GN_SSQ      },
    { "nist_suite",          GN_SSQ      }
};

int ls_gn_convention(const char *typebench)
{
    unsigned i;

    /* bench.type is strdup'ed during the parse and outlives it, so it is never
     * NULL by the time a local solver runs. Checked anyway: the alternative is
     * a strcmp against NULL if that ever stops being true. */
    if (typebench == NULL) return GN_NONE;

    for (i = 0; i < sizeof ls_gn_table / sizeof ls_gn_table[0]; i++)
        if (strcmp(typebench, ls_gn_table[i].typebench) == 0)
            return ls_gn_table[i].convention;

    return GN_NONE;
}

double ls_gn_alpha(int convention)
{
    switch (convention) {
    case GN_HALF_SSQ: return 1.0;
    /* f = ||R|| also asks dsyrk for a plain J^T*J: the -g*g^T correction and
     * the 1/||R|| factor need the complete gradient, so they are applied after
     * the product, in ls_gn_hessian_assemble (localsolvers.c, shared by
     * fides.gn and fidesc.gn). */
    case GN_NORM:     return 1.0;
    case GN_SSQ:      return 2.0;
    /* GN_NONE is the class that declares no residual convention. An XML run
     * does not get here: input_module.c refuses fides.gn for such a class
     * (ERROR[47]). A caller that reaches callfides_ or callfidesc_ some other
     * way DOES fall through to dsyrk with this alpha -- ls_gn_hessian_assemble
     * (localsolvers.c, shared by fides.gn and fidesc.gn) warns once and builds
     * 2*J^T*J (the `conv == GN_NONE` branch), because a scaled
     * J^T*J on a Jacobian that does exist is still a descent direction and a
     * better defect than aborting mid-campaign. */
    default:          return 2.0;
    }
}

/* ---- the run-time check of the convention (ls_gn.h) ---------------------
 *
 * WHY SAMPLES, AND WHY HALF_SSQ IS COMPARED AT ALL. A PEtab cost is the
 * Gaussian negative log-likelihood 0.5*sum(r^2) + 0.5*sum(log(2*pi*sigma^2)),
 * and the residuals AMICI returns are r = (y_sim - y_obs)/sigma. With the noise
 * parameters fixed (v3.0.0 - v3.2.0) the second term is a constant and the
 * residual solvers minimise the cost; with them estimated (PEtab_PL_v4_0_0: 17
 * of its 294 parameters) it is not, nl2sol and fides.gn minimise 0.5*||R||^2,
 * whose minimum in sigma is at infinity, and the cost -- which goes negative
 * there -- is not what they improve. One point cannot tell a constant from a
 * function of x: the offset f - 0.5*ssq is compared between points.
 *
 * THE TOLERANCE IS 1e-8 OF THE LARGEST |f| OR 0.5*ssq SEEN, and it is relative
 * to the cost and not to the offset because a start point can cost 1e10.
 * Measured on the deployed library at 11-13 points per variant -- the nominal
 * point, 1 % and 5 % of the box around it, the noise parameters scaled, two
 * uniform in-box points (validation/petab_sigma_residuals.py, negative-cost
 * programme 2026-10-23): on v3.0.0 - v3.2.0 the two passes simulate the same
 * model with the same options and the offset moves by 1.6e-16 - 3.1e-15 of the
 * largest cost; on v4.0.0 it ranges from -18967 to +6948 over costs up to
 * 8.5e10, i.e. by 3.0e-7 of the largest even where an in-box point makes the
 * cost huge, and by far more at the costs a local search starts from (557
 * between the nominal point, cost -1.0e4, and a point 1 % of the box away, cost
 * 7.2e4: 7.7e-3). 1e-8 is six orders of magnitude above the rounding and over an
 * order below the smallest real change measured. The first version of this
 * check had 1e-4, which the in-box points' 3.0e-7 would have passed.
 *
 * WHERE THE SAMPLES COME FROM. The start point of a search (the cost asked for
 * alone, then the residuals: two evaluations the method does not count, at most
 * LS_GN_OFFSET_TRIES tries) and, where the residual-mode value is the cost
 * itself -- HALF_SSQ (the PEtab glue returns parPE's cost with the residuals)
 * and NORM (the VEP interface evaluates the Python cost on every call) --
 * nl2sol's own evaluations in calcr_, which cost nothing: a broken convention
 * is then seen within the first search, which the start points alone (one per
 * search) never allowed before the second. Not SSQ: AMIGO's residual-mode
 * value is sum(r^2) by construction, which cannot see llk.
 *
 * ONLY THE START POINTS CLOSE THE VERDICT. calcr_'s samples (ls_gn_offset_probe)
 * can break the convention but are not counted towards the
 * LS_GN_OFFSET_SAMPLES that close it: the points of one nl2sol search are too
 * close to tell a constant offset from a term of x -- dn2fb's finite
 * differences move one coordinate by ~1e-7, and on PEtab_PL_v4_0_0 a
 * coordinate that is not a noise parameter does not move the offset at all --
 * so three of them agreeing would have ended the check as "holds" on a problem
 * where it does not. The start points of different searches are far apart. */
#define LS_GN_SSQ_TOL    0.05   /* SSQ/NORM: a different convention, not rounding */
#define LS_GN_OFFSET_TOL 1e-8   /* HALF_SSQ: the offset is not a constant */

static int    s_off_n      = 0;     /* start-point samples counted */
static int    s_off_tries  = 0;     /* start-point tries (two uncounted evaluations each) */
static int    s_off_broken = 0;
static int    s_off_warned = 0;
static int    s_off_ref    = 0;     /* HALF_SSQ: the reference offset below is set */
static double s_off_c0     = 0.0;   /* HALF_SSQ: the first sample's offset f - 0.5*ssq */
static double s_off_f0     = 0.0;   /* and its two values: the same pair again is not a sample */
static double s_off_s0     = 0.0;
static double s_off_scale  = 0.0;   /* the largest |f| or 0.5*ssq seen */

static int ls_gn_finite(double v) { return v > -DBL_MAX && v < DBL_MAX; }

int ls_gn_offset_needed(void)
{
    return !s_off_broken && s_off_n < LS_GN_OFFSET_SAMPLES;
}

/* THE TRIES ARE CAPPED, NOT ONLY THE SAMPLES. A try that gives no sample -- a
   point with no residuals (a VEP model that exposes none), a cost that is not
   finite, the first sample's point again -- left ls_gn_offset_needed() true,
   and every later search paid its two evaluations again, without end. */
int ls_gn_offset_try(void)
{
    if (!ls_gn_offset_needed() || s_off_tries >= LS_GN_OFFSET_TRIES) return 0;
    s_off_tries++;
    return 1;
}

/* One sample; `count`: a start-point sample (ls_gn_offset_sample), which counts
   towards closing the verdict, or calcr_'s (ls_gn_offset_probe), which only
   compares (see above). */
static int ls_gn_offset_take(int convention, double f, double ssq, double *ref, double *got, int count)
{
    if (!ls_gn_offset_needed()) return LS_GN_OFFSET_OK;
    if (!ls_gn_finite(f) || !ls_gn_finite(ssq)) return LS_GN_OFFSET_OK;

    if (convention == GN_SSQ || convention == GN_NORM) {
        /* The rule the check has always applied, at every sample now. */
        double expect = (convention == GN_NORM) ? sqrt(ssq) : ssq;
        double den = (fabs(f) > 0.0) ? fabs(f) : 1.0;
        if (count) s_off_n++;
        if (expect > 0.0 && fabs(f - expect) / den > LS_GN_SSQ_TOL) {
            s_off_broken = 1;
            *ref = expect;
            *got = f;
            return LS_GN_OFFSET_BROKEN;
        }
        return LS_GN_OFFSET_OK;
    }
    if (convention == GN_HALF_SSQ) {
        double c = f - 0.5 * ssq;
        double scale = fabs(f) > 0.5 * ssq ? fabs(f) : 0.5 * ssq;
        if (!s_off_ref) {
            s_off_ref = 1;
            if (count) s_off_n++;
            s_off_c0 = c;
            s_off_f0 = f;
            s_off_s0 = ssq;
            s_off_scale = scale;
            return LS_GN_OFFSET_OK;
        }
        if (count && f == s_off_f0 && ssq == s_off_s0) return LS_GN_OFFSET_OK;   /* the same point again */
        if (count) s_off_n++;
        if (scale > s_off_scale) s_off_scale = scale;
        if (fabs(c - s_off_c0) > LS_GN_OFFSET_TOL * s_off_scale) {
            s_off_broken = 1;
            *ref = s_off_c0;
            *got = c;
            return LS_GN_OFFSET_BROKEN;
        }
        return LS_GN_OFFSET_OK;
    }
    return LS_GN_OFFSET_OK;   /* GN_NONE: no residuals, nothing to compare */
}

int ls_gn_offset_sample(int convention, double f, double ssq, double *ref, double *got)
{
    return ls_gn_offset_take(convention, f, ssq, ref, got, 1);
}

int ls_gn_offset_probe(int convention, double f, double ssq, double *ref, double *got)
{
    return ls_gn_offset_take(convention, f, ssq, ref, got, 0);
}

void ls_gn_offset_warn(int convention, const char *typebench, double ref, double got, const char *where)
{
    if (s_off_warned) return;
    s_off_warned = 1;
    if (convention == GN_HALF_SSQ) {
        fprintf(stderr,
            "\n*** WARNING: the cost is NOT 0.5*sum(r^2) plus a constant in this problem (%s).\n"
            "    cost - 0.5*sum(r^2) = %.10g at the first point sampled, %.10g at %s.\n"
            "    The cost carries a term of x the residuals do not -- in PEtab, the\n"
            "    0.5*sum(log(2*pi*sigma^2)) of noise parameters that are ESTIMATED.\n"
            "    The residual-based local solvers (nl2sol.dn2fb, nl2sol.dn2gb,\n"
            "    fides.gn) minimise 0.5*||R||^2, a DIFFERENT function from the one\n"
            "    being evaluated, and push those parameters up; what they return is\n"
            "    still accepted only where the cost improves, and in a one-process run\n"
            "    nl2sol returns the point of each search with the lowest cost from now\n"
            "    on. On this problem prefer a solver that looks at the cost or its\n"
            "    gradient (dhc, fides, nlopt.*, misqp).\n\n",
            typebench ? typebench : "(null)", ref, got, where);
    } else {
        fprintf(stderr,
            "\n*** WARNING: the cost is NOT what the residuals give in this problem class's convention.\n"
            "    cost = %.10g   %s = %.10g   (relative diff. %.3g, at %s)\n"
            "    The residual-based local solvers (nl2sol.dn2fb,\n"
            "    nl2sol.dn2gb, fides.gn) minimise sum(r^2), so they would be\n"
            "    optimising a function DIFFERENT from the one being evaluated.\n"
            "    Typical cause in AMIGO: PEcost_type = 'llk', which divides by Q\n"
            "    while calcramigo_ multiplies by Q. On this problem use a\n"
            "    solver that only looks at the cost (dhc, misqp, nlopt.*).\n\n",
            got, (convention == GN_NORM) ? "||R||" : "sum(r^2)", ref,
            fabs(got - ref) / ((fabs(got) > 0.0) ? fabs(got) : 1.0), where);
    }
    fflush(stderr);
}

int ls_gn_offset_broken(void)
{
    return s_off_broken;
}

void ls_gn_offset_reset(void)
{
    s_off_n = 0;
    s_off_tries = 0;
    s_off_broken = 0;
    s_off_warned = 0;
    s_off_ref = 0;
    s_off_c0 = s_off_f0 = s_off_s0 = s_off_scale = 0.0;
}

const char *ls_gn_convention_name(int convention)
{
    switch (convention) {
    case GN_SSQ:      return "SSQ (f=sum(r^2), hess=2*J^T*J)";
    case GN_HALF_SSQ: return "HALF_SSQ (f=0.5*sum(r^2)+const, hess=J^T*J)";
    case GN_NORM:     return "NORM (f=||R||, hess=(J^TJ-gg^T)/||R||)";
    default:          return "NONE (the problem class has no residuals)";
    }
}
