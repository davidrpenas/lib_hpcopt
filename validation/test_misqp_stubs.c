/* The C symbols the real evaluate_gradient (misqp_interface.f90) references, so
 * that test_misqp_fd.f90 can drive the shipped subroutine rather than a copy.
 *
 * The objective is linear, f(x) = 2*x1 + 3*x2, so the finite difference IS the
 * derivative and the test can assert an exact value. One nominated call reports
 * DBL_MAX instead -- what the PEtab seam returns for a point AMICI cannot
 * integrate, what the AMIGO layer returns for a failed ODE solve, and what the
 * run-time budget guard returns for a point it refused to evaluate at all. */
#include <float.h>
#include <stddef.h>

static int misqp_fail_at = 0;   /* 1-based call index that reports DBL_MAX */
static int misqp_calls   = 0;
/* The largest value of each coordinate the gradient asked the objective for:
   a forward step past the upper bound shows up here. */
static double misqp_max_u[2] = { -DBL_MAX, -DBL_MAX };
/* and the smallest: a backward step past the lower bound shows up here. */
static double misqp_min_u[2] = { DBL_MAX, DBL_MAX };

/* evaluate_gradient_parallel calls the objective from several OpenMP threads
   at once, so the records are kept with atomic operations: a plain
   compare-then-store lost a larger value now and then, and
   test_misqp_step_zero then read a step of 0 (seen once in the gate,
   2026-12-10). */
static void stub_atomic_max(double *p, double v)
{
    double cur;
    __atomic_load(p, &cur, __ATOMIC_SEQ_CST);
    while (v > cur && !__atomic_compare_exchange(p, &cur, &v, 0, __ATOMIC_SEQ_CST, __ATOMIC_SEQ_CST))
        ;
}
static void stub_atomic_min(double *p, double v)
{
    double cur;
    __atomic_load(p, &cur, __ATOMIC_SEQ_CST);
    while (v < cur && !__atomic_compare_exchange(p, &cur, &v, 0, __ATOMIC_SEQ_CST, __ATOMIC_SEQ_CST))
        ;
}

void misqp_stub_reset_(int *fail_at)
{
    misqp_fail_at = *fail_at; misqp_calls = 0;
    misqp_max_u[0] = misqp_max_u[1] = -DBL_MAX;
    misqp_min_u[0] = misqp_min_u[1] = DBL_MAX;
}
int  misqp_stub_calls_(void)         { return misqp_calls; }
void misqp_stub_max_u_(double *out)  { out[0] = misqp_max_u[0]; out[1] = misqp_max_u[1]; }
void misqp_stub_min_u_(double *out)  { out[0] = misqp_min_u[0]; out[1] = misqp_min_u[1]; }

double callfitnessfunctionfortranopenmp2_(void *f, void *e, double *U,
                                          double *nlc, int *idp)
{
    (void) f; (void) e; (void) idp;
    int call;
    stub_atomic_max(&misqp_max_u[0], U[0]);
    stub_atomic_max(&misqp_max_u[1], U[1]);
    stub_atomic_min(&misqp_min_u[0], U[0]);
    stub_atomic_min(&misqp_min_u[1], U[1]);
    call = __atomic_add_fetch(&misqp_calls, 1, __ATOMIC_SEQ_CST);
    if (nlc != NULL) nlc[0] = 0.0;
    if (misqp_fail_at != 0 && call == misqp_fail_at) return DBL_MAX;
    return 2.0 * U[0] + 3.0 * U[1];
}

/* The budget guard says "keep going": what this file is about is the OTHER way
 * a gradient ends, the one that used to produce +infinity instead. */
int lsbudgetstop_(void *e, double *t_safety) { (void) e; (void) t_safety; return 0; }

/* common_functions links against these; this test never reaches them. */
double rcauchy_(void)            { return 0.0; }
double rgauss_(void)             { return 0.0; }
double getrngrandomserial_(void) { return 0.0; }
int    returnseedcounter_(void)  { return 0; }
int    returnseed_(void)         { return 0; }
int    setinfinity_(double *v)   { *v = DBL_MAX; return 0; }
int    setnan_(double *v)        { *v = 0.0; return 0; }
int    setdblmax_(double *v)     { *v = DBL_MAX; return 0; }

/* run_has_no_evaluable_point asks the run-time budget guard whether it has
   latched; common_functions.f90 therefore references this symbol, and every
   test that links common_functions.o needs it. Not latched is the ordinary
   state and the one these tests are about. */
int    lsbudgetlatchedwhy_(void)  { return 0; }
