/* The C symbols funcevalinterface.f90 references, so that test_nlc_penalty.f90
 * can link against the real module instead of a copy of it.
 *
 * The evaluation stub writes what the real evaluation writes: ineq+neq entries,
 * equalities first. That is the whole point -- the caller has to have allocated
 * room for them. */
#include <math.h>
#include <float.h>
#include <stddef.h>

#define NCONST 5                /* 4 equalities + 1 inequality */

/* What the stubbed evaluation reports back, for the tests that care. */
/* STUB_DBLMAX is what the PEtab seam returns for a point AMICI cannot
 * integrate and the AMIGO layer for a failed ODE solve; STUB_BIG is the
 * control -- a large but finite cost that must NOT count as a failure. */
enum { STUB_FINITE = 0, STUB_NAN = 1, STUB_PINF = 2, STUB_MINF = 3,
       STUB_DBLMAX = 4, STUB_BIG = 5 };
static int stub_mode = STUB_FINITE;

void stub_set_mode_(int *mode) { stub_mode = *mode; }

/* The non-finite values a Fortran test cannot write as literals: gfortran
   rejects an overflowing literal and folds 1.0d0/0.0d0 at compile time. */
void stub_specials_(double *pinf, double *minf, double *qnan)
{
    *pinf = INFINITY;
    *minf = -INFINITY;
    *qnan = NAN;
}

double callfitnessfunctionfortranopenmp_(void *f, void *e, double *U, int *D,
                                         double *Xl, double *Xm, double *nlc, int *idp)
{
    static const double c[NCONST] = { 0.0, 0.0, 0.0, 2.0, 10.0 };
    int i;
    (void) f; (void) e; (void) U; (void) D; (void) Xl; (void) Xm; (void) idp;

    if (nlc != NULL)
        for (i = 0; i < NCONST; i++) nlc[i] = c[i];

    switch (stub_mode) {
    case STUB_NAN:  return NAN;
    case STUB_PINF: return INFINITY;
    case STUB_MINF: return -INFINITY;
    case STUB_DBLMAX: return DBL_MAX;
    case STUB_BIG:  return 1.0e300;
    default:        return 0.0;
    }
}

/* EVALUATION FAILED, so that a test can assert what did and did not reach it.
   This is the library's single increment site (funcevalinterface.f90). */
static long stub_failevals = 0;
void sumfailevals_(void *e) { (void) e; stub_failevals++; }
long stub_failevals_(void)  { return stub_failevals; }
void stub_reset_failevals_(void) { stub_failevals = 0; }

/* The two budget-guard queries the shipped code asks: "was the call I just made
   a skip" (ssm_evalfc) and "why did the guard latch" (check_stopping_criteria).
   In a real run they come from ls_budget.c, which cannot be linked into a unit
   test; here the test drives them directly. */
static int stub_skipped = 0;
static int stub_latched = 0;
void stub_set_skipped_(int *v) { stub_skipped = *v; }
void stub_set_latched_(int *v) { stub_latched = *v; }
int  lsbudgetlastskipped_(void) { return stub_skipped; }
int  lsbudgetlatchedwhy_(void)  { return stub_latched; }
/* ssm_local_filters and finalize_algorithm arm the evaluation that ends their
   local search; the guard that reads it is not linked here. */
void lsbudgetendofsearch_(void) { }

int setinfinity_(double *v) { *v = INFINITY; return 0; }
int setnan_(double *v)      { *v = NAN;      return 0; }
int setdblmax_(double *v)   { *v = DBL_MAX;  return 0; }

/* The RNG side of common_functions, which this test never reaches. Present so
 * that the module links. */
double rcauchy_(void)            { return 0.0; }
double rgauss_(void)             { return 0.0; }
double getrngrandomserial_(void) { return 0.0; }
int    returnseedcounter_(void)  { return 0; }
int    returnseed_(void)         { return 0; }

/* The C side ssm_local_filters reaches for: the process id, the timing marks
 * around a local search and the improvement counter. test_shade_ls_point.f90
 * needs them only so that the extracted subroutine links; none of them decides
 * anything the test looks at. */
int  getidp_(void *e)                      { (void) e; return 0; }
void setentervalueess_(void *e, double *f) { (void) e; (void) f; }
void printverboselocaloutput_(void *e, int *d, double *u, double *f, int *i)
                                           { (void) e; (void) d; (void) u; (void) f; (void) i; }
void printverboselocaloutput2_(void *e, double *f, int *i) { (void) e; (void) f; (void) i; }
void improvelocalsolver_(void *e, double *f, double *fo)   { (void) e; (void) f; (void) fo; }

/* ac36d71 made finalize_algorithm call printcheckvtr at the end of every
 * local polish, so any test that links finalize_algorithm verbatim (this
 * file's test_finish_xbest.f90 use) now needs the symbol to link against.
 * The real one lives in output.c, which cannot be pulled into a unit test
 * (it drags in HDF5 and the rest of the output layer); nothing here checks
 * VTR-stamping behaviour, so a no-op with the right signature is enough. */
void printcheckvtr_(void *exp1_, double *best, long *evals,
                     double *currenttime, double *vtr)
{ (void) exp1_; (void) best; (void) evals; (void) currenttime; (void) vtr; }

/* ssm_local_filters asks ls_budget.c whether the count exchange of saCeSS and
 * COSHADE is armed (budgetcountarmed_), and only then for the run's total as
 * this rank knows it and the number of evaluating ranks, to cap a local search
 * to this rank's share of the evaluation budget left, or skip it; coshade's
 * LPSR reads the same
 * two. Here the exchange is off unless a test arms it (stub_set_armed_), as it
 * is for every other method and every sequential run; the view is the rank's
 * own count plus what a test says the other ranks made
 * (stub_set_count_others_), W is what it sets (1 by default), and the
 * capped/skipped notes and the views asked are counted for it to read back. */
static int  stub_armed = 0;
static long stub_count_others = 0;
static int  stub_evaluating = 1;
static long stub_ls_capped = 0, stub_ls_skipped = 0, stub_views_asked = 0;
void stub_set_armed_(int *a)          { stub_armed = *a; }
void stub_set_count_others_(long *v)  { stub_count_others = *v; }
void stub_set_evaluating_(int *w)     { stub_evaluating = *w; }
long stub_ls_capped_(void)  { return stub_ls_capped; }
long stub_ls_skipped_(void) { return stub_ls_skipped; }
long stub_views_asked_(void) { return stub_views_asked; }
int  budgetcountarmed_(void)         { return stub_armed; }
long budgetcountsyncview_(long *own) { stub_views_asked++; return *own + stub_count_others; }
long budgetcountview_(long *own)     { return *own + stub_count_others; }
int  budgetcountevaluating_(void)    { return stub_evaluating; }
void budgetcountnotesearch_(int *skipped, int *cap, int *cap_new, long *view,
                            long long *maxeval)
{
    (void) cap; (void) cap_new; (void) view; (void) maxeval;
    if (*skipped) stub_ls_skipped++;
    else          stub_ls_capped++;
}
/* What COSHADE's roulette reads before and after ssm_local_filters: the number
 * of searches skipped for want of budget, which only the note above raises, as
 * in ls_budget.c. */
long budgetcountlsskipped_(void) { return stub_ls_skipped; }
/* The nl2sol floor localsolvers.c owns, with the same rule: 2*100 evaluations
 * with the analytical Jacobian, 3*(p+2) by finite differences. */
long lsnl2solminevals_(int *p, int *gradient)
{
    return *gradient ? 200L : 3L * ((long) *p + 2L);
}
