/* fidesc -- bit-exact C11 translation of fides 0.8.2 (d6bb20b): public API.
 *
 * Contract (docs/specs/2026-11-13-fidesc-design.md §5-6, docs/specs/trace-v1.md):
 * - every place where fides raises returns a status code here; fides_status_name()
 *   gives the Python class name that the trace's `E exit status` record carries;
 * - matrices are row-major (numpy C order), n x n Hessians and m x n Jacobians;
 * - all memory is owned by the optimizer, from fides_create to fides_destroy.
 *
 * Stage P1a implements fides_create, fides_destroy and the setup phase of
 * fides_minimize (minimize.py:447-495).
 * Stage P1d implements the whole of fides_minimize (minimize.py:396-571) except
 * history_file (not supported, P1e-D1) and the logger (not reproduced, P1e-D2; stage P1e
 * adds the best-value log hook instead, P1e-D3). */
#ifndef FIDESC_H
#define FIDESC_H

#ifdef __cplusplus
extern "C" {
#endif

#define FIDESC_VERSION "0.1.0-p1d"

/* ---- status codes ------------------------------------------------------ */
enum fides_status {
    FIDES_OK = 0,
    FIDES_ERR_VALUE = 1,      /* ValueError */
    FIDES_ERR_TYPE = 2,       /* TypeError */
    FIDES_ERR_RUNTIME = 3,    /* RuntimeError (exit flags NOT_FINITE, EXCEEDED_BOUNDARY, ...) */
    FIDES_ERR_LINALG = 4,     /* numpy.linalg.LinAlgError */
    FIDES_ERR_CALLBACK = 5,   /* the objective callback returned non-zero: harness abort */
    FIDES_ERR_NOMEM = 6,      /* an allocation failed */
    FIDES_ERR_BLAS = 7,       /* an OpenBLAS build could not be loaded, or lacks a symbol */
    FIDES_ERR_UNSUPPORTED = 8 /* valid in fides, not implemented in this stage */
};

/* "ok" for FIDES_OK; "ValueError", "TypeError", "RuntimeError", "LinAlgError" for 1-4;
 * "CallbackError", "MemoryError", "BlasError", "NotImplementedError" for 5-8;
 * "UnknownStatus" for anything else. Never NULL. */
const char *fides_status_name(int status);

/* ---- exit flags (constants.py:85-100, ExitFlag) ------------------------- */
enum fides_exitflag {
    FIDES_EXIT_DID_NOT_RUN = 0,
    FIDES_EXIT_MAXITER = -1,
    FIDES_EXIT_MAXTIME = -2,
    FIDES_EXIT_NOT_FINITE = -3,
    FIDES_EXIT_EXCEEDED_BOUNDARY = -4,
    FIDES_EXIT_DELTA_TOO_SMALL = -5,
    FIDES_EXIT_FTOL = 1,
    FIDES_EXIT_XTOL = 2,
    FIDES_EXIT_GTOL = 3
};

/* ---- objective (spec §6.2, trace-v1 §6) --------------------------------- */
enum fides_fun_kind {
    FIDES_FUN_FG = 0,   /* f, g at x: fides fun returning (fval, grad) */
    FIDES_FUN_FGH = 1,  /* f, g, H at x: (fval, grad, hess) */
    FIDES_FUN_RES = 2   /* r (m) and J (m x n row-major) at x: resfun=True */
};

/* Return 0 on success. Any other value aborts the run with FIDES_ERR_CALLBACK; a point
 * that cannot be evaluated is reported as NaN outputs with return value 0 (spec §6.2).
 * FG: H is NULL. x is a scratch copy owned by fidesc; the callback must not keep it. */
typedef int (*fides_fgh_fn)(const double *x, double *f, double *g, double *H, void *ctx);
typedef int (*fides_res_fn)(const double *x, double *r, double *J, void *ctx);

typedef struct fides_fun {
    int kind;            /* enum fides_fun_kind */
    fides_fgh_fn fgh;    /* FIDES_FUN_FG and FIDES_FUN_FGH */
    fides_res_fn res;    /* FIDES_FUN_RES */
    void *ctx;           /* passed through to the callback */
} fides_fun;

/* ---- options (constants.py:15-82) --------------------------------------- */
enum fides_subspace {            /* SubSpaceDim, constants.py:40-48 */
    FIDES_SUBSPACE_2D = 0,
    FIDES_SUBSPACE_FULL = 1,
    FIDES_SUBSPACE_SCG = 2
};

enum fides_stepback {            /* StepBackStrategy, constants.py:51-62 */
    FIDES_STEPBACK_REFLECT_SINGLE = 0,
    FIDES_STEPBACK_REFLECT = 1,
    FIDES_STEPBACK_TRUNCATE = 2,
    FIDES_STEPBACK_MIXED = 3,
    FIDES_STEPBACK_REFINE = 4
};

/* Field order is the Options enum order; defaults are DEFAULT_OPTIONS
 * (constants.py:65-82); ranges are OPTION_RANGES (constants.py:194-208). */
typedef struct fides_options {
    double maxiter;           /* 1e3; integral (TypeError otherwise), [0, inf] */
    double maxtime;           /* inf; [0, inf] */
    double fatol;             /* 1e-8; [0, inf] */
    double frtol;             /* 1e-8; [0, inf] */
    double xtol;              /* 0; [0, inf] */
    double gatol;             /* 1e-6; [0, inf] */
    double grtol;             /* 0; [0, inf] */
    int subspace_solver;      /* enum fides_subspace; FIDES_SUBSPACE_2D */
    int stepback_strategy;    /* enum fides_stepback; FIDES_STEPBACK_REFLECT */
    double theta_max;         /* 0.95; (0, 1] */
    double delta_init;        /* 1.0; (0, inf) */
    double mu;                /* 0.25; [0, 1), mu <= eta */
    double eta;               /* 0.75; [0, 1) */
    double gamma1;            /* 0.25; (0, 1) */
    double gamma2;            /* 2.0; (1, inf) */
    const char *history_file; /* NULL or "" (None); a path is FIDES_ERR_UNSUPPORTED (P1e-D1) */
} fides_options;

/* Fills *o with DEFAULT_OPTIONS (constants.py:65-82). */
void fides_options_default(fides_options *o);

/* ---- Hessian approximation scheme (hessian_approximation.py) ------------ */
enum fides_hu_kind {
    FIDES_HU_NONE = 0,             /* hessian_update=None: exact H (FGH) or Gauss-Newton (RES) */
    FIDES_HU_BROYDEN = 1,          /* Broyden(phi, enforce_curv_cond=True)        :125-165 */
    FIDES_HU_BFGS = 2,             /* BFGS(enforce_curv_cond=True), phi 0.0        :168-183 */
    FIDES_HU_DFP = 3,              /* DFP(enforce_curv_cond=True), phi 1.0         :186-210 */
    FIDES_HU_SR1 = 4,              /* SR1()                                        :213-233 */
    FIDES_HU_BG = 5,               /* BG()                                         :254-267 */
    FIDES_HU_BB = 6,               /* BB()                                         :270-305 */
    FIDES_HU_HYBRID_FIXED = 7,     /* HybridFixed(happ=None, switch_iteration=20)  :345-376 */
    FIDES_HU_HYBRID_FRACTION = 8,  /* HybridFraction(happ=None, switch_threshold=0.8) :379-414 */
    FIDES_HU_FX = 9,               /* FX(happ=None, hybrid_tol=0.2)                :417-479 */
    FIDES_HU_SSM = 10,             /* SSM(phi=0.0, enforce_curv_cond=True)         :558-585 */
    FIDES_HU_TSSM = 11,            /* TSSM(phi=0.0, enforce_curv_cond=True)        :588-615 */
    FIDES_HU_GNSBFGS = 12          /* GNSBFGS(hybrid_tol=1e-06, enforce_curv_cond=True), phi 0.0 :618-661 */
};

/* Every parameter of trace-v1 §5.2. Fields that a kind does not use are 0 / 0.0 /
 * FIDES_HU_NONE; fides_hessian_update_init() writes them so. */
typedef struct fides_hessian_update {
    int kind;                    /* enum fides_hu_kind */
    double phi;                  /* BROYDEN (no Python default; init writes 0.0), BFGS 0.0, DFP 1.0,
                                    SSM/TSSM default 0.0, GNSBFGS 0.0 (fixed) */
    int enforce_curv_cond;       /* Broyden family, SSM, TSSM, GNSBFGS: default 1 (Python None acts as 0) */
    int inner;                   /* HYBRID_FIXED, HYBRID_FRACTION, FX: happ, default FIDES_HU_BFGS;
                                    any kind 1..12 (NONE or out of range: FIDES_ERR_VALUE). A
                                    non-iterative inner (7..12) gives FIDES_ERR_TYPE at its first
                                    inner update, as fides' TypeError. An inner hybrid or FX takes
                                    its own defaults (inner BFGS, 20, 0.8, 0.2); the inner's own
                                    inner cannot be chosen. */
    double inner_phi;            /* inner BROYDEN, SSM, TSSM: given; BFGS, GNSBFGS 0, DFP 1 (fixed) */
    int inner_enforce_curv_cond; /* inner Broyden family, SSM, TSSM, GNSBFGS: default 1 */
    long switch_iteration;       /* HYBRID_FIXED: default 20 */
    double switch_threshold;     /* HYBRID_FRACTION: default 0.8 */
    double hybrid_tol;           /* FX: default 0.2; GNSBFGS: default 1e-6 */
} fides_hessian_update;

/* Fills *hu with the constructor defaults of `kind` (trace-v1 §5.2 "Signatures behind
 * the defaults"); an unknown kind gives FIDES_HU_NONE with every field zero. */
void fides_hessian_update_init(fides_hessian_update *hu, int kind);

/* ---- result ------------------------------------------------------------- */
/* Filled by fides_minimize on every return, error returns included. The pointers
 * point into the optimizer and stay valid until the next fides_minimize or
 * fides_destroy. Names follow the Optimizer attributes the trace records
 * (trace-v1 §4.4). */
typedef struct fides_result {
    int status;               /* the value fides_minimize returned */
    int exitflag;             /* opt.exitflag (enum fides_exitflag) */
    long iterations;          /* opt.iteration */
    long nfev;                /* objective calls made on this optimizer since fides_create
                                 (not reset by fides_minimize; subtract the previous value
                                 for a per-call count) */
    int initialized;          /* 1 once the setup reached log_step_initial (minimize.py:491):
                                 fval, x, grad and hess below are then defined */
    double fval;              /* opt.fval */
    const double *x;          /* opt.x, n */
    const double *grad;       /* opt.grad, n */
    const double *hess;       /* opt.hess, n x n row-major */
    double fval_min;          /* opt.fval_min (inf if no finite point was seen) */
    const double *x_min;      /* opt.x_min, n; defined when fval_min is finite */
    const double *grad_min;   /* opt.grad_min, n; defined when fval_min is finite */
    int stopped;              /* 1: the run ended because the monitor returned non-zero
                                 (status FIDES_OK, exitflag FIDES_EXIT_MAXITER); C-only */
} fides_result;

/* ---- optimizer ---------------------------------------------------------- */
typedef struct fides_optimizer fides_optimizer;

/* Optimizer.__init__ (minimize.py:218-367). n parameters; m residuals (FIDES_FUN_RES,
 * else ignored); lb, ub of length n (copied); lb and ub may be NULL when n == 0; fun
 * copied; hu NULL means no scheme; options NULL means fides_options_default. On success
 * *out is a new optimizer and FIDES_OK is returned; otherwise *out is NULL and the status
 * is the class of the exception fides raises on the same input (ValueError, TypeError), or
 * FIDES_ERR_UNSUPPORTED for what P1d does not cover (n < 1, n == 0 included; m < 1 in
 * RES mode; a non-empty history_file,
 * "" being None as in fides), FIDES_ERR_BLAS, FIDES_ERR_NOMEM. FIDES_ERR_UNSUPPORTED
 * comes after the checks of fides, so it never hides their class (decision 4). With
 * several invalid options the class is that of the first faulty member in Options order,
 * which differs from fides (first faulty key in dict order) only when maxiter is
 * non-integral and an earlier dict key has a range or enum fault. */
int fides_create(fides_optimizer **out, int n, int m, const double *lb, const double *ub,
                 const fides_fun *fun, const fides_hessian_update *hu,
                 const fides_options *options);

/* Frees everything fides_create allocated; NULL is a no-op. */
void fides_destroy(fides_optimizer *opt);

/* fides_minimize flags */
#define FIDES_MIN_HESS0_FROM_FUN 2u  /* hess0='hess': initialise the scheme from H(x0); hess0 must be NULL */
/* minimize(x0, start_id=None, hess0=hess0) (minimize.py:396-571): the setup, the iteration
 * loop, the result. x0 has n entries; hess0 is NULL (identity) or an n x n row-major initial
 * approximation, used only with a scheme (fides ignores it otherwise). x0 and hess0 may be
 * the x and the hess of the previous result of this optimizer (res.x, res.hess): the run
 * then starts again from that point. Returns FIDES_OK or the class of the exception fides
 * raises; *res (if not NULL) is filled on every return. Checked first, in this order (C-only):
 * opt NULL -> FIDES_ERR_VALUE (*res zeroed with status FIDES_ERR_VALUE);
 * called while a fides_minimize of opt runs (from its monitor) -> FIDES_ERR_UNSUPPORTED;
 * a flag other than FIDES_MIN_HESS0_FROM_FUN -> FIDES_ERR_VALUE. */
int fides_minimize(fides_optimizer *opt, const double *x0, const double *hess0, unsigned flags,
                   fides_result *res);

/* P1d Task 10 -- stop hook (stop_hook_design_2026-11-24.md). The monitor and the objective
 * must leave the floating-point environment unchanged (rounding mode, FTZ/DAZ); fidesc does
 * not check it. Calling fides_destroy on the optimizer from the monitor or the objective is
 * undefined. */
typedef struct fides_progress {
    long iteration;          /* iterations completed; 0 = only x0 evaluated */
    long nfev;               /* cumulative since fides_create, as fides_result.nfev */
    double fval;             /* accepted iterate: bitwise the value the next trial is compared against */
    double delta;            /* trust-region radius for the next iteration */
    double fval_min;         /* track_minimum's fval_min (finite fval, grad and hess) */
    int n;
    const double *x, *grad;  /* accepted iterate; read-only views, valid only during the call */
} fides_progress;
typedef int (*fides_monitor_fn)(const fides_progress *p, void *ctx);   /* non-zero = stop */
/* Sets (fn non-NULL) or clears (fn NULL) the monitor; it persists across fides_minimize
 * calls. C-only: FIDES_ERR_VALUE for opt NULL; FIDES_ERR_UNSUPPORTED while a fides_minimize
 * of opt runs. */
int fides_set_monitor(fides_optimizer *opt, fides_monitor_fn fn, void *ctx);

/* P1e -- best-value log (docs/specs/2026-12-04-p1e-design.md, P1e-D3). Called each time
 * fides' fval_min strictly decreases: at x0 and after any trial, accepted or rejected,
 * whose fval, grad and hess are all finite and whose fval is below every earlier one of
 * this fides_minimize call. nfev is the number of that evaluation, cumulative since
 * fides_create; a failed call is counted, so numbers skip across fides_minimize calls. x
 * (n values) is a read-only view valid only during the call. The same floating-point and
 * fides_destroy rules as the monitor apply. */
typedef void (*fides_log_fn)(long nfev, double fbest, int n, const double *x, void *ctx);
/* Sets (fn non-NULL) or clears (fn NULL) the log and its ctx; off after fides_create; it
 * persists across fides_minimize calls. C-only: FIDES_ERR_VALUE for opt NULL;
 * FIDES_ERR_UNSUPPORTED while a fides_minimize of opt runs; nothing changes on refusal. */
int fides_set_log(fides_optimizer *opt, fides_log_fn fn, void *ctx);

/* Ready-made handler (P1e-D3): one line on stderr, "fides: nfev %ld fbest %.17g\n"; n, x
 * and ctx unused. Pass it to fides_set_log to get the default output. The number format
 * follows LC_NUMERIC: fidesc never calls setlocale. */
void fides_log_stderr(long nfev, double fbest, int n, const double *x, void *ctx);

#ifdef __cplusplus
}
#endif

#endif /* FIDESC_H */
