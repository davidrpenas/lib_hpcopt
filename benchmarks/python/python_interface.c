#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <float.h>   /* DBL_MAX: the "non-evaluable point" value convention */
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <structure_paralleltestbed.h>
#include <python_interface.h>

#ifdef MPI2
#include <mpi.h>
#endif

#define PYTHON_EXE "/opt/cesga/2020/software/Core/python/3.9.9/bin/python3"
#define PIP_EXE    "/opt/cesga/2020/software/Core/python/3.9.9/bin/pip3"

/*
 * Saved main-thread state. After the interpreter is initialised we release
 * the GIL held by the main thread and remember its thread state here. The
 * population is evaluated inside an "!$OMP PARALLEL DO" region, so the fitness
 * callback may run on an OpenMP worker thread. Every Python call must then
 * acquire the GIL via PyGILState_Ensure(); without releasing the main GIL a
 * worker thread would either block forever or (as observed) segfault inside
 * _PyObject_Call.
 */
static PyThreadState *g_py_main_tstate = NULL;

/*
 * Rank 0 checks that required Python packages are installed; all ranks then
 * sync at a barrier before Py_Initialize() so no worker races the install.
 */
static void ensure_python_deps(void) {
    int rank = 0;
#ifdef MPI2
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif

    if (rank == 0) {
        if (system(PYTHON_EXE " -c 'import numba' 2>/dev/null") != 0) {
            fprintf(stderr, "[python_interface] numba not found — installing via pip...\n");
            fflush(stderr);
            system(PIP_EXE " install numba -q");
        }
    }

#ifdef MPI2
    MPI_Barrier(MPI_COMM_WORLD);
#endif
}

/* Optional Python function that returns the residual vector. Kept here in a
 * static (one Python module per process) to avoid adding a field to
 * experiment_total, which would force a full rebuild. */
static PyObject *g_py_res_func = NULL;
/* Analytic residual Jacobian (forward sensitivities of the Euler scheme).
 * Optional: if the module does not define it, nl2sol.dn2gb will warn. */
static PyObject *g_py_jac_func = NULL;
/* The loaded module. Only python_reference_point (a validation helper) reads
 * it; the optimisation path never touches it. */
static PyObject *g_py_module = NULL;

/*
 * HPCOPT_VEP_FD_GRAD=1 forces the central finite-difference gradient even on a
 * problem that exposes an analytic Jacobian. It exists so the validation can
 * measure the two paths against each other on the same points; nothing in a
 * production run should set it. Read once: getenv on every evaluation would be
 * work done on the hottest path to answer a question that cannot change.
 */
static int vep_force_fd_gradient(void)
{
    static int cached = -1;
    if (cached < 0) {
        const char *e = getenv("HPCOPT_VEP_FD_GRAD");
        cached = (e != NULL && e[0] != '\0' && strcmp(e, "0") != 0) ? 1 : 0;
    }
    return cached;
}

/* The gradient comes from the Jacobian only if the module exposes BOTH
 * callables: g = J^T R / ||R|| needs the residuals as much as the Jacobian. */
static int vep_analytic_gradient_available(void)
{
    return (!vep_force_fd_gradient() && g_py_jac_func != NULL && g_py_res_func != NULL);
}

int python_gradient_is_analytic(void)
{
    return vep_analytic_gradient_available();
}

/*
 * What ||R|| says about the point, for the analytic gradient g = J^T R/||R||.
 * A free function, and not an `if` buried in the callback, so the three cases
 * can be asserted without an interpreter (validation/test_vep_norm_verdict.c
 * extracts this body verbatim).
 *
 * The middle case is the one that was wrong. ||R|| == 0 and ||R|| non-finite
 * were handled by the same `else` branch, which returned a gradient of zeros:
 *   - for ||R|| == 0 that is correct and it is the optimum (the residuals
 *     vanish, the cost is at its floor);
 *   - for ||R|| non-finite -- a NaN anywhere in R, i.e. a simulation that
 *     failed -- a zero gradient tells every gradient-based solver "you are at a
 *     stationary point". L-BFGS then stops and declares success at a point the
 *     model could not even evaluate. It is the same false-optimum shape already
 *     fixed on the AMIGO path (benchmark_amigo_dl.c: g = 2 J^T R = 0 when the
 *     sensitivity failed) and in fitnessfunction_nlopt.
 * A non-evaluable point gets NO gradient and the DBL_MAX value that
 * fitnessfunction_nlopt and fides_eval_cb use for exactly this, so the search
 * rejects the trial point instead of converging onto it.
 */
int vep_norm_verdict(double nrm)
{
    if (nrm > 0.0 && isfinite(nrm)) return VEP_NORM_USABLE;
    if (nrm == 0.0)                 return VEP_NORM_EXACT_ZERO;  /* not NaN: NaN != 0 */
    return VEP_NORM_NON_EVALUABLE;                               /* NaN, +inf */
}

int init_python(const char * string1, const char * string2, void *data){

     PyObject *pModule, *pFunc, *pName;
     experiment_total *exp1;

     exp1 = (experiment_total *) data;

     ensure_python_deps();

     Py_Initialize();
     PyRun_SimpleString("import sys");
     PyRun_SimpleString("sys.path.append( \"./benchmarks/python\" )");

     pName = PyUnicode_DecodeFSDefault(string1);
     if (pName == NULL) printf("error null pname \n");

     pModule = PyImport_Import(pName);
     Py_DECREF(pName);

     pFunc = NULL;
     if (pModule != NULL) {
         pFunc = PyObject_GetAttrString(pModule, string2);
     } else {
         PyErr_Print();
         fprintf(stderr, "Failed to load \"%s\"\n", string1);
     }

     exp1->execution.pFunc   = pFunc;
     exp1->execution.pModule = pModule;

     /* Residuals: OPTIONAL. If the module does not define them the error is
      * cleared and the run continues in cost-only mode (nl2sol reports that it
      * found no residuals). */
     if (pModule != NULL) {
         g_py_res_func = PyObject_GetAttrString(pModule, "residuals_function");
         if (g_py_res_func == NULL) PyErr_Clear();
         g_py_jac_func = PyObject_GetAttrString(pModule, "residuals_jacobian_function");
         if (g_py_jac_func == NULL) PyErr_Clear();
         g_py_module = pModule;
     }

     /* Warm the HPCOPT_VEP_FD_GRAD cache here, on the main thread, before any
      * OpenMP worker can reach call_to_obj_function_python: two threads racing
      * to fill a static int would both write the same value, but there is no
      * reason to leave the race in place when the answer is already known. */
     (void) vep_force_fd_gradient();

     /* Release the main-thread GIL so OpenMP workers can acquire it. */
     if (g_py_main_tstate == NULL) {
         g_py_main_tstate = PyEval_SaveThread();
     }

     return 1;
}


/* Evaluate the Python cost function at x (length n). Caller must hold the GIL.
 * Returns 1e10 on failure. */
static double py_eval_cost(PyObject *pFunc, double *x, int n)
{
    double fx = 1e10;
    PyObject *pArgs = PyTuple_New(1);
    PyObject *plist1 = PyList_New(n);
    int i;
    for (i = 0; i < n; i++)
        PyList_SetItem(plist1, i, PyFloat_FromDouble(x[i]));
    PyTuple_SetItem(pArgs, 0, plist1);   /* steals plist1 */
    PyObject *pValue = PyObject_CallObject(pFunc, pArgs);
    Py_DECREF(pArgs);
    if (pValue != NULL) {
        fx = PyFloat_AsDouble(pValue);
        Py_DECREF(pValue);
    } else if (PyErr_Occurred()) {
        PyErr_Print();
    }
    return fx;
}

/* Evaluate residuals_function at x. Returns a freshly allocated array of
 * *size_r elements, or NULL. The caller must hold the GIL. */
static double *py_eval_seq(PyObject *fn, double *x, int n, int *size_out)
{
    *size_out = 0;
    if (!(fn && PyCallable_Check(fn))) return NULL;

    PyObject *pArgs = PyTuple_New(1);
    PyObject *plist = PyList_New(n);
    int i;
    for (i = 0; i < n; i++)
        PyList_SetItem(plist, i, PyFloat_FromDouble(x[i]));
    PyTuple_SetItem(pArgs, 0, plist);          /* steals plist */
    PyObject *pVal = PyObject_CallObject(fn, pArgs);
    Py_DECREF(pArgs);
    if (pVal == NULL) { if (PyErr_Occurred()) PyErr_Print(); return NULL; }

    PyObject *pSeq = PySequence_Fast(pVal, "the function must return a sequence");
    Py_DECREF(pVal);
    if (pSeq == NULL) { if (PyErr_Occurred()) PyErr_Print(); return NULL; }

    Py_ssize_t m = PySequence_Fast_GET_SIZE(pSeq);
    double *R = NULL;
    if (m > 0) {
        R = (double *) malloc((size_t) m * sizeof(double));
        for (i = 0; i < (int) m; i++)
            R[i] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(pSeq, i));
        *size_out = (int) m;
    }
    Py_DECREF(pSeq);
    return R;
}


void* call_to_obj_function_python(double *x, void *data) {

    double fx = 1e10;
    int i;
    PyObject *pFunc;
    int size_x;
    output_function *res;
    experiment_total *exp1;
    PyGILState_STATE gstate;
    double *R = NULL, *Jm = NULL;
    int m = 0, sj = 0;
    int grad_from_jacobian;
    /* Set when the residuals or the Jacobian fetched below are not finite,
     * i.e. the simulation failed at this point: see the verdict block after the
     * two py_eval_seq calls and the hand-over block at the end. */
    int point_not_evaluable = 0;
    double r_norm = 0.0;

    exp1  = (experiment_total *) data;
    pFunc = exp1->execution.pFunc;

    size_x = (*exp1).test.bench.dim;
    res    = (output_function *) calloc(1, sizeof(output_function));
    grad_from_jacobian = exp1->execution.compute_gradient
                         && vep_analytic_gradient_available();

    /* This callback may run on an OpenMP worker thread: hold the GIL. */
    gstate = PyGILState_Ensure();

    if (!(pFunc && PyCallable_Check(pFunc))) {
        if (PyErr_Occurred()) PyErr_Print();
        PyGILState_Release(gstate);
        return res;
    }

    fx = py_eval_cost(pFunc, x, size_x);

    /* Derivative-free solvers and the global phase leave every compute_* flag
     * at 0, so they pay for the cost evaluation above and nothing else. */
    /* nl2sol (dn2fb/dn2gb) asks for residuals: VEP exposes them because its cost
     * is ||R|| and the residual is X_model - X_obs. Given R, dn2fb builds its
     * own Jacobian by finite differences. */
    if (exp1->execution.compute_residual || grad_from_jacobian) {
        R = py_eval_seq(g_py_res_func, x, size_x, &m);
    }

    if (exp1->execution.compute_jacobian || grad_from_jacobian) {
        Jm = py_eval_seq(g_py_jac_func, x, size_x, &sj);
    }

    /* THE VERDICT IS ON WHAT WAS FETCHED, NOT ON THE GRADIENT BRANCH.
     *
     * It used to live inside the `grad_from_jacobian` switch below, so it was
     * reached only when this call was also building the analytic gradient. Two
     * routine callers ask for the residuals or the Jacobian WITHOUT that:
     *   - callfides_ in Gauss-Newton mode, setcomputeopt_(exp1,1,1,1,0,1) --
     *     residuals and Jacobian, gradient off;
     *   - any run with HPCOPT_VEP_FD_GRAD=1, which clears
     *     vep_analytic_gradient_available() and so clears grad_from_jacobian.
     * Both then handed a NaN J straight through to callfides_, which checks
     * only NULL and the size (localsolvers.c, the dsyrk call) and turns one NaN
     * entry into a Hessian that is NaN everywhere.
     *
     * One check, here, on the residual norm and on every entry of J. `r_norm`
     * is kept for the gradient branch: the norm is computed once. */
    if (R != NULL && m > 0) {
        for (i = 0; i < m; i++) r_norm += R[i] * R[i];
        r_norm = sqrt(r_norm);
        if (vep_norm_verdict(r_norm) == VEP_NORM_NON_EVALUABLE)
            point_not_evaluable = 1;
    }
    if (Jm != NULL && sj > 0) {
        int k;
        for (k = 0; k < sj; k++) {
            if (!isfinite(Jm[k])) { point_not_evaluable = 1; break; }
        }
    }
    if (point_not_evaluable) {
        /* The DBL_MAX convention fitnessfunction_nlopt and fides_eval_cb read
         * as "reject this point". The cost the Python objective returned may
         * itself be finite -- a module can return a number where the residuals
         * are NaN -- but a point whose derivative is garbage must not look like
         * a candidate, and this is the value that says so everywhere else. */
        fx = DBL_MAX;
    }

    /* The VEP cost is f = ||R||, so grad f = J^T R / ||R||: ONE analytic
     * Jacobian instead of the 2*dim cost evaluations the central difference
     * below needs. MEASURED, on P1-P4 at dim 18-85 once numba has compiled
     * (validation/validate_vep_gradient.py --fd prints both times per point):
     * 0.06-0.13 s for an analytic gradient against 0.34-0.43 s for a
     * finite-difference one, 3.4-5.7x per point. The "~100 s per gradient at dim 85"
     * this comment used to claim was the JIT compile of the very first call
     * read as the steady-state cost; the whole --fd comparison runs inside the
     * login-node suite in ~40 s. Speed is the smaller half of the win: the
     * analytic gradient is EXACT, while the stencil carries an
     * O(h^2) + O(eps/h) error that a line search feels first near a minimum,
     * exactly where the search has to decide whether it has converged.
     * When both the Jacobian and the gradient are asked for -- fides.gn -- R
     * and J are fetched once and serve both.
     *
     * J arrives COLUMN-MAJOR m x dim, which is the layout calcj_ fills dr__
     * with for NL2SOL: column j starts at Jm + j*m. */
    if (grad_from_jacobian && !point_not_evaluable && R != NULL && Jm != NULL
        && m > 0 && (long) sj == (long) m * (long) size_x) {
        double nrm = r_norm;
        int j;
        switch (vep_norm_verdict(nrm)) {
        case VEP_NORM_USABLE: {
            double *g = (double *) malloc(size_x * sizeof(double));
            for (j = 0; j < size_x; j++) {
                const double *col = Jm + (size_t) j * (size_t) m;
                double acc = 0.0;
                for (i = 0; i < m; i++) acc += col[i] * R[i];
                g[j] = acc / nrm;
            }
            res->g = g;
            res->size_grad = size_x;
            /* The formula rests on f = ||R||; check it ONCE instead of assuming
             * it. If the module's objective is not the norm of the residuals it
             * exposes, J^T R/||R|| is the gradient of a different function and
             * every gradient-based search on this problem is quietly minimising
             * something else. (This is also why py_eval_cost above is not
             * replaced by nrm: at ~2 ms against the 65-120 ms this branch
             * spends on the residual and Jacobian calls, it buys ~2% and is the
             * only cross-check there is between the two Python entry points.)
             * The `static` is raced by OpenMP workers at worst into printing
             * the warning twice, which is the same trade the amigo_dl warnings
             * already make. */
            {
                static int premise_checked = 0;
                if (!premise_checked) {
                    premise_checked = 1;
                    if (!(fabs(fx - nrm) <= 1e-9 * (nrm > 1.0 ? nrm : 1.0)))
                        fprintf(stderr, "[python_interface] WARNING: the objective "
                                "returns %.17g where ||R|| is %.17g. The analytic "
                                "gradient J^T R/||R|| is the gradient of ||R||, so "
                                "it is not the gradient of this objective.\n",
                                fx, nrm);
                }
            }
            break;
        }
        case VEP_NORM_EXACT_ZERO: {
            /* ||R|| = 0 is the floor of f and the one point where ||R|| is not
             * differentiable. An exact zero gradient is the honest answer, and
             * it is the optimum: the observations were generated there. */
            double *g = (double *) calloc((size_t) size_x, sizeof(double));
            res->g = g;
            res->size_grad = size_x;
            break;
        }
        default:
            /* Non-finite ||R||: a NaN or an overflow in R, i.e. the simulation
             * failed at this point. NOT a zero gradient -- see vep_norm_verdict.
             * res->g stays NULL and the value becomes DBL_MAX, the convention
             * fitnessfunction_nlopt and fides_eval_cb read as "reject this
             * point", so no solver can mistake it for a stationary one.
             * Unreachable since the verdict moved above this branch, which is
             * guarded on it; kept so the three cases of vep_norm_verdict stay
             * exhaustive at the one place that spells them out. When the point
             * is not evaluable, the fallback below is guarded on
             * !point_not_evaluable too, so res->g stays NULL and
             * res->size_grad stays 0: there is no gradient to hand back. */
            fx = DBL_MAX;
            point_not_evaluable = 1;
            break;
        }
    } else if (exp1->execution.compute_gradient && !point_not_evaluable) {
        /* Fallback: no analytic Jacobian on this problem (P5-P8 expose none),
         * the Jacobian call failed, or HPCOPT_VEP_FD_GRAD forces this path.
         * Central differences on the cost: 2*dim extra Python evaluations. */
        double *g = (double *) malloc(size_x * sizeof(double));
        for (i = 0; i < size_x; i++) {
            double xi = x[i];
            double h = 1e-6 * (fabs(xi) > 1.0 ? fabs(xi) : 1.0);
            x[i] = xi + h; double fp = py_eval_cost(pFunc, x, size_x);
            x[i] = xi - h; double fm = py_eval_cost(pFunc, x, size_x);
            x[i] = xi;
            g[i] = (fp - fm) / (2.0 * h);
        }
        res->g = g;
        res->size_grad = size_x;
    }

    /* R and J belong to the caller only when the caller asked for them; what
     * was fetched just to build the gradient is released here.
     *
     * AND NOT WHEN THE POINT IS NOT EVALUABLE. ||R|| came back non-finite, so R
     * carries the NaN or the overflow that made it so, and J was computed from
     * the same failed simulation. The cost above is already DBL_MAX, which every
     * caller reads as "reject this point" -- but fides.gn does not look at the
     * cost before it builds its Gauss-Newton Hessian: callfides_ hands res->J
     * straight to dsyrk, and one NaN in J is a NaN in every entry of H. Hand
     * back sizes 0 and nothing to read, which is what "there is no derivative
     * here" means everywhere else in this library. */
    if (point_not_evaluable) {
        free(R);  R  = NULL;
        free(Jm); Jm = NULL;
    }
    if (exp1->execution.compute_residual && R != NULL) {
        res->R = R; res->size_r = m;
    } else if (R != NULL) {
        free(R);
    }
    if (exp1->execution.compute_jacobian && Jm != NULL) {
        res->J = Jm; res->size_j = sj;
    } else if (Jm != NULL) {
        free(Jm);
    }

    PyGILState_Release(gstate);

    res->value = fx;
    return res;
}


/*
 * params_true from the loaded module: the parameter vector the benchmark's
 * observations were generated from. --derivcheck-vep builds its validation
 * points around it so they land where the model is well behaved; NOTHING in the
 * optimisation path uses it, and a module without the attribute simply returns
 * NULL. The caller owns the returned array.
 */
double *python_reference_point(int *n)
{
    PyGILState_STATE gstate;
    PyObject *pAttr, *pSeq;
    double *out = NULL;
    Py_ssize_t k, len;

    *n = 0;
    if (g_py_module == NULL) return NULL;

    gstate = PyGILState_Ensure();
    pAttr = PyObject_GetAttrString(g_py_module, "params_true");
    if (pAttr == NULL) {
        PyErr_Clear();
        PyGILState_Release(gstate);
        return NULL;
    }
    pSeq = PySequence_Fast(pAttr, "params_true must be a sequence");
    Py_DECREF(pAttr);
    if (pSeq == NULL) {
        PyErr_Clear();
        PyGILState_Release(gstate);
        return NULL;
    }
    len = PySequence_Fast_GET_SIZE(pSeq);
    if (len > 0) {
        out = (double *) malloc((size_t) len * sizeof(double));
        for (k = 0; k < len; k++)
            out[k] = PyFloat_AsDouble(PySequence_Fast_GET_ITEM(pSeq, k));
        *n = (int) len;
    }
    Py_DECREF(pSeq);
    PyGILState_Release(gstate);
    return out;
}


int end_python(void *data) {
    PyObject *pModule, *pFunc;
    experiment_total *exp1;

    exp1    = (experiment_total *) data;
    pFunc   = exp1->execution.pFunc;
    pModule = exp1->execution.pModule;

    /* Re-acquire the GIL on the main thread before finalising. */
    if (g_py_main_tstate != NULL) {
        PyEval_RestoreThread(g_py_main_tstate);
        g_py_main_tstate = NULL;
    }

    Py_XDECREF(pFunc);
    Py_XDECREF(pModule);

    if (Py_FinalizeEx() < 0)
        return 120;
    return 0;
}
