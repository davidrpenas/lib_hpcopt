/* fidesc skeleton (P1a Task 1): the version, the status names and the ABI tables
 * against which harness/tests/test_c_skeleton.py checks the ctypes mirrors of
 * harness/fidesc_ffi.py (struct sizes, member offsets, constant values). */
#include <stddef.h>
#include <string.h>

#include "fidesc.h"
#include "fidesc_internal.h"

const char *fx_version(void)
{
    return FIDESC_VERSION;
}

const char *fides_status_name(int status)
{
    switch (status) {
    case FIDES_OK: return "ok";
    case FIDES_ERR_VALUE: return "ValueError";
    case FIDES_ERR_TYPE: return "TypeError";
    case FIDES_ERR_RUNTIME: return "RuntimeError";
    case FIDES_ERR_LINALG: return "LinAlgError";
    case FIDES_ERR_CALLBACK: return "CallbackError";
    case FIDES_ERR_NOMEM: return "MemoryError";
    case FIDES_ERR_BLAS: return "BlasError";
    case FIDES_ERR_UNSUPPORTED: return "NotImplementedError";
    default: return "UnknownStatus";
    }
}

struct abi_type { const char *type; size_t size; };
struct abi_field { const char *type, *field; size_t offset; };
struct abi_const { const char *name; long value; };

#define TYP(T) { #T, sizeof(T) }
#define FLD(T, f) { #T, #f, offsetof(T, f) }
#define CST(c) { #c, (long) (c) }

static const struct abi_type abi_types[] = {
    TYP(fides_fun), TYP(fides_options), TYP(fides_hessian_update), TYP(fides_result),
    TYP(fx_funout), TYP(fx_evaluator), TYP(fx_minimum), TYP(fx_hess_state),
    TYP(fx_runspec), TYP(fides_optimizer),
    TYP(fx_secular_args),
    TYP(fx_subspace),
    TYP(fides_progress),
};

static const struct abi_field abi_fields[] = {
    FLD(fides_fun, kind), FLD(fides_fun, fgh), FLD(fides_fun, res), FLD(fides_fun, ctx),

    FLD(fides_options, maxiter), FLD(fides_options, maxtime), FLD(fides_options, fatol),
    FLD(fides_options, frtol), FLD(fides_options, xtol), FLD(fides_options, gatol),
    FLD(fides_options, grtol), FLD(fides_options, subspace_solver),
    FLD(fides_options, stepback_strategy), FLD(fides_options, theta_max),
    FLD(fides_options, delta_init), FLD(fides_options, mu), FLD(fides_options, eta),
    FLD(fides_options, gamma1), FLD(fides_options, gamma2), FLD(fides_options, history_file),

    FLD(fides_hessian_update, kind), FLD(fides_hessian_update, phi),
    FLD(fides_hessian_update, enforce_curv_cond), FLD(fides_hessian_update, inner),
    FLD(fides_hessian_update, inner_phi), FLD(fides_hessian_update, inner_enforce_curv_cond),
    FLD(fides_hessian_update, switch_iteration), FLD(fides_hessian_update, switch_threshold),
    FLD(fides_hessian_update, hybrid_tol),

    FLD(fides_result, status), FLD(fides_result, exitflag), FLD(fides_result, iterations),
    FLD(fides_result, nfev), FLD(fides_result, initialized), FLD(fides_result, fval),
    FLD(fides_result, x), FLD(fides_result, grad), FLD(fides_result, hess),
    FLD(fides_result, fval_min), FLD(fides_result, x_min), FLD(fides_result, grad_min),
    FLD(fides_result, stopped),

    FLD(fx_funout, n), FLD(fx_funout, m), FLD(fx_funout, fval), FLD(fx_funout, x),
    FLD(fx_funout, grad), FLD(fx_funout, hess), FLD(fx_funout, res), FLD(fx_funout, sres),

    FLD(fx_evaluator, fun), FLD(fx_evaluator, nargout), FLD(fx_evaluator, resfun),
    FLD(fx_evaluator, n), FLD(fx_evaluator, m), FLD(fx_evaluator, nfev),
    FLD(fx_evaluator, xeval),

    FLD(fx_minimum, n), FLD(fx_minimum, fval_min), FLD(fx_minimum, x_min),
    FLD(fx_minimum, grad_min),

    FLD(fx_hess_state, cfg), FLD(fx_hess_state, n), FLD(fx_hess_state, hess),
    FLD(fx_hess_state, diff), FLD(fx_hess_state, A), FLD(fx_hess_state, sdiff),
    FLD(fx_hess_state, switched), FLD(fx_hess_state, inner),

    FLD(fx_runspec, run_id), FLD(fx_runspec, problem), FLD(fx_runspec, mode),
    FLD(fx_runspec, hess), FLD(fx_runspec, options), FLD(fx_runspec, n),
    FLD(fx_runspec, lb), FLD(fx_runspec, ub), FLD(fx_runspec, x0), FLD(fx_runspec, nrec),

    FLD(fides_optimizer, n), FLD(fides_optimizer, m), FLD(fides_optimizer, fun),
    FLD(fides_optimizer, options), FLD(fides_optimizer, hu), FLD(fides_optimizer, has_scheme),
    FLD(fides_optimizer, lb), FLD(fides_optimizer, ub), FLD(fides_optimizer, mlb),
    FLD(fides_optimizer, mub), FLD(fides_optimizer, ev), FLD(fides_optimizer, hs),
    FLD(fides_optimizer, fo), FLD(fides_optimizer, cur), FLD(fides_optimizer, x),
    FLD(fides_optimizer, grad), FLD(fides_optimizer, hess), FLD(fides_optimizer, fval),
    FLD(fides_optimizer, min), FLD(fides_optimizer, delta), FLD(fides_optimizer, delta_iter),
    FLD(fides_optimizer, tr_ratio), FLD(fides_optimizer, sgnorm0),
    FLD(fides_optimizer, iteration), FLD(fides_optimizer, iterations_since_tr_update),
    FLD(fides_optimizer, n_intermediate_tr_radius), FLD(fides_optimizer, converged),
    FLD(fides_optimizer, exitflag), FLD(fides_optimizer, initialized),
    FLD(fides_optimizer, trace),
    FLD(fides_optimizer, starttime), FLD(fides_optimizer, paths),
    FLD(fides_optimizer, v), FLD(fides_optimizer, dv), FLD(fides_optimizer, d),
    FLD(fides_optimizer, trial), FLD(fides_optimizer, x_new), FLD(fides_optimizer, s),
    FLD(fides_optimizer, y), FLD(fides_optimizer, gamma), FLD(fides_optimizer, yb),
    FLD(fides_optimizer, shess), FLD(fides_optimizer, wk), FLD(fides_optimizer, hu_paths),
    FLD(fides_optimizer, monitor_fn), FLD(fides_optimizer, monitor_ctx),
    FLD(fides_optimizer, busy), FLD(fides_optimizer, stopped),
    FLD(fides_optimizer, log_fn), FLD(fides_optimizer, log_ctx),
    FLD(fides_progress, iteration), FLD(fides_progress, nfev), FLD(fides_progress, fval),
    FLD(fides_progress, delta), FLD(fides_progress, fval_min), FLD(fides_progress, n),
    FLD(fides_progress, x), FLD(fides_progress, grad),
    FLD(fx_secular_args, n), FLD(fx_secular_args, w), FLD(fx_secular_args, ev),
    FLD(fx_secular_args, delta), FLD(fx_secular_args, work),
    FLD(fx_subspace, n), FLD(fx_subspace, k), FLD(fx_subspace, layout),
    FLD(fx_subspace, colinc), FLD(fx_subspace, a),
};

static const struct abi_const abi_consts[] = {
    CST(FIDES_OK), CST(FIDES_ERR_VALUE), CST(FIDES_ERR_TYPE), CST(FIDES_ERR_RUNTIME),
    CST(FIDES_ERR_LINALG), CST(FIDES_ERR_CALLBACK), CST(FIDES_ERR_NOMEM), CST(FIDES_ERR_BLAS),
    CST(FIDES_ERR_UNSUPPORTED),
    CST(FIDES_EXIT_DID_NOT_RUN), CST(FIDES_EXIT_MAXITER), CST(FIDES_EXIT_MAXTIME),
    CST(FIDES_EXIT_NOT_FINITE), CST(FIDES_EXIT_EXCEEDED_BOUNDARY),
    CST(FIDES_EXIT_DELTA_TOO_SMALL), CST(FIDES_EXIT_FTOL), CST(FIDES_EXIT_XTOL),
    CST(FIDES_EXIT_GTOL),
    CST(FIDES_FUN_FG), CST(FIDES_FUN_FGH), CST(FIDES_FUN_RES),
    CST(FIDES_SUBSPACE_2D), CST(FIDES_SUBSPACE_FULL), CST(FIDES_SUBSPACE_SCG),
    CST(FIDES_STEPBACK_REFLECT_SINGLE), CST(FIDES_STEPBACK_REFLECT),
    CST(FIDES_STEPBACK_TRUNCATE), CST(FIDES_STEPBACK_MIXED), CST(FIDES_STEPBACK_REFINE),
    CST(FIDES_HU_NONE), CST(FIDES_HU_BROYDEN), CST(FIDES_HU_BFGS), CST(FIDES_HU_DFP),
    CST(FIDES_HU_SR1), CST(FIDES_HU_BG), CST(FIDES_HU_BB), CST(FIDES_HU_HYBRID_FIXED),
    CST(FIDES_HU_HYBRID_FRACTION), CST(FIDES_HU_FX), CST(FIDES_HU_SSM), CST(FIDES_HU_TSSM),
    CST(FIDES_HU_GNSBFGS),
    CST(FIDES_MIN_HESS0_FROM_FUN),
    CST(FX_ROW), CST(FX_COL), CST(FX_NPL), CST(FX_SPL),
    CST(FX_CBLAS_ROWMAJOR), CST(FX_CBLAS_COLMAJOR), CST(FX_CBLAS_NOTRANS),
    CST(FX_CBLAS_TRANS), CST(FX_CBLAS_UPPER), CST(FX_CBLAS_LOWER),
    CST(FX_NUM_OPTIONS),
    CST(FX_NONFINITE_NONE), CST(FX_NONFINITE_FVAL), CST(FX_NONFINITE_GRAD),
    CST(FX_NONFINITE_HESS),
    CST(FX_IT_E), CST(FX_RUNSPEC_ID_MAX), CST(FX_RS_BAD), CST(FX_RS_MORE), CST(FX_RS_DONE),
    CST(FX_NEWTON_FVAL0), CST(FX_NEWTON_CLOSE), CST(FX_NEWTON_ZERO_DERIV),
    CST(FX_NEWTON_MAXITER), CST(FX_NEWTON_BAD_TOL), CST(FX_NEWTON_BAD_MAXITER),
    CST(FX_NEWTON_HOOK),
    CST(FX_BRENTQ_ENDPOINT), CST(FX_BRENTQ_CONVERGED), CST(FX_BRENTQ_SIGNERR),
    CST(FX_BRENTQ_CONVERR), CST(FX_BRENTQ_NAN), CST(FX_BRENTQ_BAD_XTOL),
    CST(FX_BRENTQ_BAD_RTOL), CST(FX_BRENTQ_BAD_MAXITER), CST(FX_BRENTQ_HOOK),
    CST(FX_S1D_DELTA0), CST(FX_S1D_S_ZERO), CST(FX_S1D_INTERIOR), CST(FX_S1D_BOUNDARY),
    CST(FX_B1D_AUX0), CST(FX_B1D_ROOT0), CST(FX_B1D_ROOT1), CST(FX_B1D_ROOT0_TIE),
    CST(FX_B1D_NAN_QS),
    CST(FX_STEP_ZERO), CST(FX_STEP_POSDEF), CST(FX_STEP_INDEF), CST(FX_STEP_HARD),
    CST(FX_SND_POSDEF_OUTSIDE), CST(FX_SND_SECULAR_GE0), CST(FX_SND_NEWTON_OK),
    CST(FX_SND_NEWTON_RUNTIME), CST(FX_SND_NEWTON_NORM_TOO_LARGE),
    CST(FX_SND_NEWTON_SKIPPED_POLE), CST(FX_SND_MU_HI_ROOT), CST(FX_SND_BRENTQ_OK),
    CST(FX_SND_BRENTQ_RUNTIME), CST(FX_SND_BRENTQ_VALUE), CST(FX_SND_RET_INDEF_2ND),
    CST(FX_SND_2ND_NORM_TOO_LARGE), CST(FX_SND_HARD), CST(FX_SND_HARD_SCALED),
    CST(FX_SND_HARD_WMIN),
    CST(FX_SBD_MODEL_INCREASE), CST(FX_SBD_RELEASED_T0), CST(FX_SBD_NOT_ACTIVE),
    CST(FX_SBD_LAM_MIN_OK), CST(FX_SBD_MAXITER),
    CST(FX_OP_ADD), CST(FX_OP_SUB), CST(FX_OP_MUL), CST(FX_OP_DIV),
    CST(FX_LSTSQ_GELSD), CST(FX_LSTSQ_GELSY), CST(FX_HOOK_FORCE_FALSE),
    CST(FX_TRS_ND), CST(FX_TRS_2D), CST(FX_TRS_CGS), CST(FX_TRS_TRR), CST(FX_TRS_TRT),
    CST(FX_TRS_G), CST(FX_TRS_REF),
    CST(FX_TRS_P_N1), CST(FX_TRS_P_CASE0), CST(FX_TRS_P_CASE1), CST(FX_TRS_P_CASE2),
    CST(FX_TRS_P_PARALLEL), CST(FX_TRS_P_NEWTON_GELSY), CST(FX_TRS_P_NEWTON_GRAD),
    CST(FX_TRS_P_NORMALIZE_SKIP), CST(FX_TRS_P_K0), CST(FX_TRS_P_K1), CST(FX_TRS_P_KN),
    CST(FX_TRS_P_NO_NONZERO), CST(FX_TRS_P_ALPHA0), CST(FX_TRS_P_ALPHA1),
    CST(FX_TRS_P_ALPHA_MID), CST(FX_TRS_P_CG_INIT), CST(FX_TRS_P_CG_CURV),
    CST(FX_TRS_P_CG_BOUNDARY), CST(FX_TRS_P_CG_RESID), CST(FX_TRS_P_CG_CONV),
    CST(FX_TRS_P_CG_MAXITER), CST(FX_TRS_P_CG_NSS0), CST(FX_TRS_P_CG_ETA),
    CST(FX_TRS_P_REF_IMMOVABLE), CST(FX_TRS_P_REF_SC_NONFINITE), CST(FX_TRS_P_REF_PULLBACK),
    CST(FX_TRS_P_REF_FALLBACK), CST(FX_TRS_P_TRUNC_EMPTY), CST(FX_TRS_P_BOUNCE_NOT_SUBSET),
    CST(FX_TRS_P_BOUNCE_SHORT), CST(FX_TRS_P_BOUNCE_LONG),
    CST(FX_TR_P_STEPBACK), CST(FX_TR_P_REFINE_K1), CST(FX_TR_P_RFL_ALPHA1),
    CST(FX_TR_P_RFL_BOUNCE), CST(FX_TR_P_RFL_MAXN), CST(FX_TR_P_TRN_ALPHA1),
    CST(FX_TR_P_TRN_EMPTY), CST(FX_TR_P_SEL_TIE), CST(FX_TR_P_SEL_NAN),
    CST(FX_HU_P_BROY_SKIP), CST(FX_HU_P_BROY_C0), CST(FX_HU_P_BROY_C0_ANYU),
    CST(FX_HU_P_BROY_NOCURV), CST(FX_HU_P_BROY_PHI), CST(FX_HU_P_PHI_OUTSIDE),
    CST(FX_HU_P_SR1_SKIP), CST(FX_HU_P_BB_SKIP), CST(FX_HU_P_BB_DZERO),
    CST(FX_HU_P_SWITCH_ACTIVE), CST(FX_HU_P_SWITCH_DECIDED), CST(FX_HU_P_HFIX_GATE_TEST),
    CST(FX_HU_P_HFIX_GATE_BODY), CST(FX_HU_P_HFRAC_GATE_TEST), CST(FX_HU_P_HFRAC_GATE_BODY),
    CST(FX_HU_P_FX_SETMAT), CST(FX_HU_P_FX_ELSE), CST(FX_HU_P_GNSBFGS_IF),
    CST(FX_HU_P_GNSBFGS_ELSE), CST(FX_HU_P_INNER_TYPE),
    CST(FX_LP_P_SGNORM0), CST(FX_LP_P_NONFINITE_TRIAL_MSG), CST(FX_LP_P_ACCEPTED),
    CST(FX_LP_P_TRR_NONFINITE), CST(FX_LP_P_TRR_PRED_NONPOS), CST(FX_LP_P_TRR_RATIO_NAN),
    CST(FX_LP_P_TRR_INCREASE), CST(FX_LP_P_TRR_DELTA_OVERFLOW), CST(FX_LP_P_TRR_INTERIOR_ETA),
    CST(FX_LP_P_TRR_DECREASE), CST(FX_LP_P_TRR_INTERMEDIATE), CST(FX_LP_P_TRR_ACCEPT_LE_MU),
    CST(FX_LP_P_EIGVALSH), CST(FX_LP_P_EIG_NONFINITE), CST(FX_LP_P_SADDLE), CST(FX_LP_P_FTOL),
    CST(FX_LP_P_XTOL), CST(FX_LP_P_GTOL_ABS), CST(FX_LP_P_GTOL_REL),
    CST(FX_LP_P_STOP_CONVERGED), CST(FX_LP_P_STOP_MAXITER), CST(FX_LP_P_STOP_MAXTIME),
    CST(FX_LP_P_STOP_DELTA), CST(FX_LP_P_STOP_MONITOR), CST(FX_LP_P_RAISE_NOT_FINITE),
    CST(FX_LP_P_RAISE_TR), CST(FX_LP_P_EXCEEDED_BOUNDARY_TRIAL), CST(FX_LP_P_RAISE_EVAL),
    CST(FX_LP_P_RAISE_EIGVALSH), CST(FX_LP_P_RAISE_HESS_TYPE), CST(FX_LP_P_RAISE_IN_BOUNDS),
    CST(FX_LP_P_STEP_SHIFT),
};

#define COUNT(a) (sizeof(a) / sizeof((a)[0]))

long fx_abi_size(const char *type)
{
    size_t i;

    for (i = 0; i < COUNT(abi_types); i++)
        if (strcmp(abi_types[i].type, type) == 0)
            return (long) abi_types[i].size;
    return -1;
}

long fx_abi_nfields(const char *type)
{
    size_t i;
    long k = 0;

    if (fx_abi_size(type) < 0)
        return -1;
    for (i = 0; i < COUNT(abi_fields); i++)
        if (strcmp(abi_fields[i].type, type) == 0)
            k++;
    return k;
}

long fx_abi_offset(const char *type, const char *field)
{
    size_t i;

    for (i = 0; i < COUNT(abi_fields); i++)
        if (strcmp(abi_fields[i].type, type) == 0 && strcmp(abi_fields[i].field, field) == 0)
            return (long) abi_fields[i].offset;
    return -1;
}

int fx_abi_const(const char *name, long *value)
{
    size_t i;

    for (i = 0; i < COUNT(abi_consts); i++)
        if (strcmp(abi_consts[i].name, name) == 0) {
            *value = abi_consts[i].value;
            return 0;
        }
    return -1;
}
