/*
 * Runtime loader for lib_cell_cycle_petab_bench.so using dlopen/dlsym.
 * Compiled only when -DPETAB is defined.
 *
 * The fat .so exports:
 *   load_benchmark_SystemBiology(int)   -- initialise chosen problem variant
 *   evalSB_(double *)                   -- cost evaluation (one-arg version)
 *   output_h5  (char *)                 -- HDF5 output path global
 *   dim        (int)                    -- problem dimension set by load
 *   parpe_VTR_default (double)          -- target value
 *   return_benchmark  (char *)          -- variant name string
 */

#include <dlfcn.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "benchmark_cellcycle_petab_dl.h"
#include <structure_paralleltestbed.h>   /* lib_hpcopt output_function + experiment_total */

typedef void *(*fp_evalSB_raw_t)(double *);        /* evalSB_ / cost_eval_petab   */
typedef void *(*fp_evalSB_res_t)(double *, void *); /* evalSB_residuals(U, data)  */
typedef int   (*fp_load_t)(int);

/* EXACT mirror of the output_function struct the PEtab .so was compiled with
 * (its own structure_paralleltestbed.h). The field ORDER/LAYOUT differs from
 * lib_hpcopt's output_function, so we must read the .so's return value through
 * THIS layout and copy fields across by name — a naive cast to lib_hpcopt's
 * struct would misread every field past `value` (this is the ABI seam that,
 * left implicit, silently corrupts data — cf. the shadebounds_ bug). */
typedef struct {
    double  value;          /* 0  */
    double *g;              /* 8   (unused by cost_eval_petab) */
    double *R;              /* 16  residuals */
    int     size_r;         /* 24  */
    double *J;              /* 32  (unused) */
    int     size_j;         /* 40  */
    int     size_g;         /* 44  */
    double *gradient;       /* 48  dNLL/dtheta (filled in gradient mode) */
    int     size_gradient;  /* 56  */
} petab_raw_out;

static void            *g_handle      = NULL;
static fp_load_t        g_load        = NULL;
static fp_evalSB_raw_t  g_eval_raw    = NULL;   /* evalSB_ : cost, PARPE_OPTION_SOLVE=1 */
static fp_evalSB_raw_t  g_cost_eval   = NULL;   /* cost_eval_petab : raw, honors env    */
static fp_evalSB_res_t  g_eval_res    = NULL;   /* evalSB_residuals : sets mode 2       */
/* Residual Jacobian: FLAT signature with output parameters, chosen on purpose
 * so it does not depend on the offsets of petab_raw_out. */
typedef void (*fp_evalSB_jac_t)(double *, double **, int *, double **, int *);
static fp_evalSB_jac_t  g_eval_jac    = NULL;   /* evalSB_jacobian_raw */
static const char      *g_output_path = "";

/* ------------------------------------------------------------------ */
static void *dl_sym_checked(const char *name)
{
    dlerror();
    void *sym = dlsym(g_handle, name);
    const char *err = dlerror();
    if (err) {
        fprintf(stderr, "[petab_dl] dlsym(%s): %s\n", name, err);
        return NULL;
    }
    return sym;
}

/* Flag-honoring evaluation: compute ONLY what the active local solver asked for
 * via setcomputeopt_ (exp->execution.compute_*). The global phase and
 * derivative-free solvers leave the flags at 0 => cost only (PARPE_OPTION_SOLVE=1,
 * no sensitivity solve). Residuals (nl2sol.dn2fb) use PARPE_OPTION_SOLVE=2;
 * gradient (LBFGS/VAR1) uses the adjoint path. Reads the .so's return through the
 * mirror struct and copies into a fresh lib_hpcopt output_function.
 *
 * What the .so exposes: value, R, the gradient (= dNLL/dtheta) and, since the
 * evalSB_jacobian_raw entry point was wired, the analytic residual Jacobian J
 * built from the AMICI forward sensitivities. A point where the sensitivity
 * solve fails comes back with size 0, which is the library's way of saying "no
 * Jacobian here", not a Jacobian of zeros; validation/validate_petab_jacobian.py
 * checks J column by column against finite differences of R.
 *
 * WHICH SOLVERS THIS ACTUALLY SUPPORTS. The residual-based ones -- nl2sol.dn2fb,
 * nl2sol.dn2gb, fides.gn -- are supported for PEtab_PL_v3_0_0 ... v3_2_0. They
 * are NOT supported for PEtab_PL_v4_0_0, for two separate reasons, both measured
 * in internal note 2026-09-14-petab-v4-gradient:
 *   - there is no Jacobian at any box point tried: the augmented forward system
 *     runs out of /amiciOptions/maxsteps, and the residual pass and the
 *     sensitivity pass then return residuals from different simulations (4.3);
 *   - where the Jacobian does exist, J^T R is short by the derivative of the
 *     0.5*sum(log(2*pi*sigma^2)) term on the 17 ESTIMATED noise parameters of
 *     that variant. AMICI's residual is (y_sim - y_obs)/sigma, so 0.5*||R||^2 is
 *     the cost MINUS that term. On v3.x the noise parameters are fixed and the
 *     term is a constant, so J^T R is the gradient of the cost; on v4.0.0 it is
 *     the gradient of a DIFFERENT function, whose minimum in sigma is at
 *     infinity. A Gauss-Newton step built on it is systematically wrong in 17 of
 *     the 294 coordinates even when every column of J is right (5.3).
 *     FIXED IN THE GLUE since 2026-10-23 (PL_4_0_0_SIGMA_RESIDUALS in
 *     PEtab_PL_v4_0_0_estimate_noise_cost_function.cpp): the residual and the
 *     Jacobian passes ask AMICI for the sigma residuals, and 0.5*||R||^2 is the
 *     cost minus a constant again (validation/petab_sigma_residuals.py, block 3p).
 *     It reaches a run when lib_cell_cycle_petab_bench.so is rebuilt from that
 *     source (tools/build_petab_so.sh builds a private one); the first reason
 *     stands.
 * Gradient-based solvers (nlopt.LBFGS, nlopt.VAR1, fides) use the adjoint
 * gradient and carry none of that; on v4.0.0 they must be ready to be told there
 * is no derivative at a point -- the size_gradient == 0 warning below. */
static void *evalSB_petab_wrapper(double *x, void *exp_)
{
    experiment_total *exp = (experiment_total *) exp_;
    int want_res  = exp ? exp->execution.compute_residual : 0;
    int want_grad = exp ? exp->execution.compute_gradient : 0;
    int want_jac  = exp ? exp->execution.compute_jacobian : 0;

    output_function *out = (output_function *) calloc(1, sizeof(output_function));
    if (!out) return NULL;

    if (!want_res && !want_grad && !want_jac) {  /* jac also skips the cost-only path */
        /* cost only — evalSB_ sets PARPE_OPTION_SOLVE=1 internally */
        petab_raw_out *raw = (petab_raw_out *) g_eval_raw(x);
        out->value = raw->value;
        /* Free whatever came back. cost_eval_petab USED TO allocate the
         * gradient buffer (calloc dim) unconditionally, even in cost-only mode,
         * and the global phase leaked sizeof(double)*dim on EVERY evaluation
         * (valgrind: "1,144 bytes definitely lost" = 143 doubles for
         * PL_v3_0_0). Since task 3.9 it allocates that buffer only in gradient
         * mode, so on this path the pointer is normally NULL -- these frees are
         * what keeps the leak fixed for an older .so and for the residual
         * fields, not dead code. */
        if (raw->gradient) free(raw->gradient);
        if (raw->R)        free(raw->R);
        if (raw->J)        free(raw->J);
        free(raw);
        return out;
    }

    /* Residuals: use the dedicated evalSB_residuals (it sets PARPE_OPTION_SOLVE=2
     * and the full reporting mode that actually populates R). Gradient: adjoint
     * path via cost_eval_petab with mode 0.
     *
     * The "0"/"1"/"2" below are PARPE_EVAL_GRADIENT / PARPE_EVAL_COST /
     * PARPE_EVAL_RESIDUALS, named once in
     *   benchmarks/systemsBiology/lib_cell_cycle_petab/source/
     *       benchmarks/systemsBiology/parPE/parpe_eval_modes.h
     * and used by name on that side. They cannot be taken FROM that header here:
     * it lives inside the benchmark's own vendored copy of this project, the
     * CORE build has no include path into it, and adding one would make the CORE
     * binary's compilation depend on a nested copy of itself. So the numbering
     * is mirrored by hand and both files say so; these two comments are the only
     * thing linking them, and a renumbering has to touch both. */
    petab_raw_out *raw;
    if (want_grad) {
        setenv("PARPE_OPTION_SOLVE", "0", 1);
        raw = (petab_raw_out *) (g_cost_eval ? g_cost_eval(x) : g_eval_raw(x));
    } else if (want_jac && !want_res && g_eval_jac) {
        /* Jacobian only: calcj_ of nl2sol.dn2gb, which reads res->J and nothing
         * else. evalSB_jacobian_raw below runs ONE forward-sensitivity pass and
         * returns J together with the residuals of that same simulation, so the
         * residual call this branch used to make was pure duplication: it cost
         * parPE's own evaluate (an adjoint solve, because the gradient vector
         * was never empty) plus a second AMICI pass for the residuals, and the
         * Jacobian then added a third pass. The only piece still missing here is
         * the cost, and evalSB_ produces it with no sensitivities at all. */
        raw = (petab_raw_out *) g_eval_raw(x);
    } else {
        raw = (petab_raw_out *) (g_eval_res ? g_eval_res(x, NULL) : g_eval_raw(x));
    }

    out->value = raw->value;
    /* Analytical Jacobian: its own path, it does not go through the mirror
     * struct. Requested before the rest so that R and J come out of the same
     * simulation. */
    if (want_jac && g_eval_jac) {
        double *J = NULL, *Rj = NULL; int sj = 0, sr = 0;
        g_eval_jac(x, &J, &sj, &Rj, &sr);
        /* Same criterion as in benchmark_amigo_dl.c: a Jacobian with non-finite
         * entries, or identically zero, is NOT a Jacobian. Handing it to NL2SOL
         * makes the step come out NaN, the whole X turns NaN and from then on
         * every AMICI simulation fails -- and failing costs it far more than
         * succeeding: measured on v3.0.1, a single dn2gb local search went past
         * 28 minutes without returning (job 8761597_0, TIMEOUT). Better to say
         * there is no Jacobian: calcj_ signals NL2SOL with NF=0 and NL2SOL stops
         * with IV(1)=65. */
        int bad = 0;
        if (J && sj > 0) {
            int k, nz = 0;
            for (k = 0; k < sj; k++) {
                double v = J[k];
                if (v != v || v > 1e300 || v < -1e300) { bad++; }
                else if (v != 0.0) { nz++; }
            }
            if (!bad && nz == 0) bad = -1;      /* identically zero */
            if (bad) {
                static int warned = 0;
                if (!warned) {
                    warned = 1;
                    fprintf(stderr, "[petab_dl] WARNING: the AMICI sensitivity failed "
                            "(%s): no Jacobian is exposed at that point.\n",
                            bad < 0 ? "J identically zero"
                                    : "J has non-finite entries");
                }
            }
        }
        if (J && sj > 0 && !bad) { out->J = J; out->size_j = sj; }
        else if (J) free(J);
        if (Rj && sr > 0 && out->R == NULL) { out->R = Rj; out->size_r = sr; }
        else if (Rj) free(Rj);
    }

    /* DO NOT OVERWRITE THE R THAT IS PAIRED WITH THE JACOBIAN. The branch above
     * already stores in out->R the residuals returned by g_eval_jac, that is,
     * the ones from THE SAME simulation that produced J -- exactly what the
     * comment in the Jacobian block says it is after. This block used to
     * overwrite it blindly with raw->R, which comes from ANOTHER call: fides.gn
     * and nl2sol were then handed a J and an R from different simulations, the
     * same defect d8b5854 fixed in calcj_ (Jacobian and residuals from different
     * points). On top of that the previous pointer was dropped without being
     * freed: a leak the size of the residual vector PER EVALUATION.
     *
     * raw->R is taken only when there is no paired one already. Whichever is not
     * taken is released by the cleanup block below. */
    if (want_res && raw->R && raw->size_r > 0 && out->R == NULL) {
        out->R = raw->R; out->size_r = raw->size_r;   /* transfer ownership */
        raw->R = NULL;
    }
    if (want_grad && raw->gradient && raw->size_gradient > 0) {
        out->g = raw->gradient; out->size_grad = raw->size_gradient;
        raw->gradient = NULL;
    } else if (want_grad) {
        /* A gradient was asked for and none came back. The .so reports that
         * by setting size_gradient to 0, and out->size_grad stays 0, which is
         * what the gradient-based local solvers read as "no derivative at this
         * point". TWO different situations arrive here, and out->value is what
         * tells them apart: the point is not evaluable at all (value == DBL_MAX,
         * e.g. v4.0.0's sigma = 0 corner), or the cost is perfectly ordinary and
         * only the adjoint solve failed (value FINITE -- which is what
         * eval_cost_PL_4_0_0 returns there, instead of declaring a region the
         * search can explore to be forbidden). Silent is the wrong thing to be
         * about either: a run where it happens at every point looks exactly like
         * a run where the solver simply does not move. Said once per process, so
         * it cannot flood an MPI log. */
        static int warned_no_gradient = 0;
        if (!warned_no_gradient) {
            warned_no_gradient = 1;
            fprintf(stderr, "[petab_dl] WARNING: a gradient was requested and the "
                    "benchmark returned none (size_gradient = 0): the point is not "
                    "evaluable or the sensitivity solve did not converge. The "
                    "gradient-based local solvers see no derivative there.\n");
        }
    }
    /* free any buffers we did NOT take over, then the container */
    if (raw->R)        free(raw->R);
    if (raw->gradient) free(raw->gradient);
    free(raw);

    setenv("PARPE_OPTION_SOLVE", "1", 1);   /* restore cost-only default */
    return out;
}

/* ------------------------------------------------------------------ */
void petab_dl_set_output_path(const char *path)
{
    g_output_path = path ? path : "";
}

int petab_dl_open(const char *so_path)
{
    /* PARPE_NUM_SIMULATION_TRIALS IS LEFT AT parPE's DEFAULT OF 6 HERE, AND THIS
     * IS WHY -- because pinning it to 1 is the obvious fix and it was measured
     * to cost more than it buys.
     *
     * The mechanism: parPE's runAndLogSimulation retries a failed simulation up
     * to PARPE_NUM_SIMULATION_TRIALS times and, on every retry, MULTIPLIES the
     * adjoint and quadrature tolerances by 1e2 (multiConditionProblem.cpp:
     * 319-321 and :411-431). By trial 5 the quadrature tolerances are rtolQ 1e0
     * and atolQ 1e-4, the backward solve finishes inside its step budget,
     * AMICI_SUCCESS comes back, and a quadrature computed at a tolerance of
     * order 1 is returned to this library AS A VALID GRADIENT. That is the whole
     * of the v4.0.0 defect measured in
     * internal note 2026-09-14-petab-v4-gradient section 2, and v3.0.0-v3.2.0
     * still reach parPE `evaluate` with the same loop armed.
     *
     * What setenv("PARPE_NUM_SIMULATION_TRIALS", "1", 0) here actually does,
     * measured on v3.0.0 with validation/petab_gradient_absent.py at three box
     * points (bounds midpoint, random:12345, random:777), task 3.8a:
     *
     *     trials = 6   gradient mode: finite cost, size_gradient = 143
     *     trials = 1   gradient mode: value = inf, size_gradient = 0
     *                  cost-only mode: the SAME finite cost, both times
     *
     * So one trial does not merely withhold a relaxed gradient: parPE reports
     * functionEvaluationFailure for the whole evaluation and the point comes
     * back NON-EVALUABLE, at points whose cost the cost-only path computes
     * without trouble. The "a gradient that failed is not a point that cannot be
     * evaluated" contract task 3.9 gave the v4.0.0 wrapper does not exist on the
     * path through parPE `evaluate`, so there is nowhere for the finite cost to
     * survive. A 50 s saCeSS/nlopt.LBFGS login run on PEtab_PL_v3_0_0 with one
     * trial made ZERO successful gradient evaluations -- every local search
     * returned DBL_MAX after a single evaluation -- against one search of 32
     * evaluations with the default.
     *
     * Pinning the trial count therefore has to come WITH that contract on this
     * path, and that is a change to how a failed parPE evaluation is reported,
     * not a one-line environment default. Recorded, not applied. */

    dlerror();
    g_handle = dlopen(so_path, RTLD_NOW | RTLD_GLOBAL | RTLD_DEEPBIND);
    if (!g_handle) {
        fprintf(stderr, "[petab_dl] dlopen(%s): %s\n", so_path, dlerror());
        return -1;
    }

    g_load = (fp_load_t) dl_sym_checked("load_benchmark_SystemBiology");
    if (!g_load) goto fail;

    g_eval_raw = (fp_evalSB_raw_t) dl_sym_checked("evalSB_");
    if (!g_eval_raw) goto fail;

    /* Optional: raw cost_eval_petab for the derivative modes (honors env mode).
     * Not fatal if absent (older .so) — derivative solvers just won't get data. */
    g_cost_eval = (fp_evalSB_raw_t) dlsym(g_handle, "cost_eval_petab");
    g_eval_res  = (fp_evalSB_res_t) dlsym(g_handle, "evalSB_residuals");
    g_eval_jac = (fp_evalSB_jac_t) dlsym(g_handle, "evalSB_jacobian_raw");
    /* Push the stored output path into the .so's output_h5 global */
    char **out_h5 = (char **) dl_sym_checked("output_h5");
    if (out_h5) *out_h5 = (char *) g_output_path;

    return 0;

fail:
    dlclose(g_handle);
    g_handle = NULL;
    return -1;
}

int petab_dl_load(int bench_id)
{
    if (!g_load) return -1;
    return g_load(bench_id);
}

petab_eval_fn_t petab_dl_get_eval_fn(void)
{
    return evalSB_petab_wrapper;
}

int petab_dl_get_dim(void)
{
    int *p = (int *) dl_sym_checked("dim");
    return p ? *p : 0;
}

double petab_dl_get_vtr(void)
{
    double *p = (double *) dl_sym_checked("parpe_VTR_default");
    return p ? *p : 0.0;
}

const char *petab_dl_get_name(void)
{
    char **p = (char **) dl_sym_checked("return_benchmark");
    return (p && *p) ? *p : "PETAB";
}

void petab_dl_close(void)
{
    if (g_handle) {
        dlclose(g_handle);
        g_handle = NULL;
    }
}

