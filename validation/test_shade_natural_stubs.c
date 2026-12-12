/* The C symbols common_functions.f90 references, for test_shade_natural.f90:
 * the scripted LCG of test_donor_stubs.c, and gauss/cauchy draws that return
 * their centre, so calc_CR_F hands back exactly the memory it reads (CR = 1,
 * F = 0.5). Not linkable with test_donor_stubs.c or test_nlc_stubs.c, and
 * without lsbudgetlatchedwhy_: the real ls_budget.o is linked (evaluationinterface.c,
 * which holds shadebounds_, needs it) and defines it. */
#include <math.h>
#include <float.h>
static unsigned long long lcg_state = 1ULL;
double getrngrandomserial_(void *e) { (void) e; lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
                                      return (double) (lcg_state >> 11) / 9007199254740992.0; }
double rgauss_(void *e, double *mu, double *sigma)  { (void) e; (void) sigma; return *mu; }
double rcauchy_(void *e, double *mu, double *sigma) { (void) e; (void) sigma; return *mu; }
int returnseedcounter_(void) { return 0; }
int returnseed_(void)        { return 0; }
int setinfinity_(double *v)  { *v = INFINITY; return 0; }
int setnan_(double *v)       { *v = NAN; return 0; }
int setdblmax_(double *v)    { *v = DBL_MAX; return 0; }
