/* The C symbols common_functions.f90 references, with a SCRIPTED RNG so the
 * donor-draw test is reproducible and needs neither the GSL nor the rest of
 * the C side.
 *
 * test_nlc_stubs.c also defines getrngrandomserial_, but returning a constant
 * 0.0 -- which would make every draw the same index and the rejection loops
 * spin forever. Hence a separate stub: a deterministic 64-bit LCG, uniform in
 * [0,1). The two files must never be linked together. */

static unsigned long long lcg_state = 1ULL;

/* How many numbers have been drawn: test_de_crossover holds the DE kernel to
   "no draw at all" on the path where its donor draw has no legal value. The
   count does not touch the sequence, so every other test is unchanged. */
static long long lcg_calls = 0;
long long donor_stub_calls_(void) { return lcg_calls; }

double getrngrandomserial_(void *e)
{
    (void) e;
    lcg_calls++;
    lcg_state = lcg_state * 6364136223846793005ULL + 1442695040888963407ULL;
    /* Top 53 bits, scaled to [0,1). */
    return (double) (lcg_state >> 11) / 9007199254740992.0;
}

double rcauchy_(void)           { return 0.0; }
double rgauss_(void)            { return 0.0; }
int    returnseedcounter_(void) { return 0; }
int    returnseed_(void)        { return 0; }

/* apply_update_solution_adapt reads INF, NaN and DBL_MAX through these, the
 * same three symbols test_nlc_stubs.c defines. Both files define them because
 * neither may be linked with the other: their RNGs disagree on purpose. */
#include <math.h>
#include <float.h>

int setinfinity_(double *v) { *v = INFINITY; return 0; }
int setnan_(double *v)      { *v = NAN;      return 0; }
int setdblmax_(double *v)   { *v = DBL_MAX;  return 0; }

/* run_has_no_evaluable_point asks the run-time budget guard whether it has
   latched; common_functions.f90 therefore references this symbol, and every
   test that links common_functions.o needs it. Not latched is the ordinary
   state and the one these tests are about. */
int    lsbudgetlatchedwhy_(void)  { return 0; }
