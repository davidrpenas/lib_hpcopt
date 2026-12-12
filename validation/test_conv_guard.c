/* Checks the arithmetic of the cost-convention guard
 * (ls_check_residual_convention in localsolvers.c).
 *
 * The cluster test can only show that the guard does NOT fire where the problem
 * is consistent (B2). That does not tell a correct guard apart from one that
 * never fires. What is checked here is the other half: that it DOES fire on the
 * discrepancy produced by PEcost_type='llk', without needing an llk model.
 *
 * Situation reproduced (AMIGO):
 *   d_i = y_sim - y_obs          raw residual
 *   r_i = d_i * Q_i              what calcramigo_ delivers, ALWAYS this way
 *   lsq: cost = sum (d_i*Q_i)^2  == sum r^2      -> consistent,   must NOT warn
 *   llk: cost = sum (d_i/Q_i)^2  != sum r^2      -> inconsistent, MUST warn
 *
 *   gcc -O0 -o t test_conv_guard.c -lm && ./t
 */
#include <stdio.h>
#include <math.h>

#define M 5

/* same expression as the guard */
static int warns(double cost, const double *r, int m)
{
    double ssq = 0.0, ref, rel;
    int i;
    for (i = 0; i < m; i++) ssq += r[i] * r[i];
    ref = (fabs(cost) > 0.0) ? fabs(cost) : 1.0;
    rel = fabs(cost - ssq) / ref;
    return (ssq > 0.0 && rel > 0.05);
}

int main(void)
{
    /* Q values differing from each other: were they all equal the discrepancy
     * would be a global factor and the case would come out easier than it
     * really is. */
    double d[M] = { 0.30, -0.70,  1.20, -0.15,  0.50 };
    double Q[M] = { 2.00,  0.50,  1.50,  4.00,  0.25 };
    double r[M], cost_lsq = 0.0, cost_llk = 0.0;
    int i, failures = 0;

    for (i = 0; i < M; i++) {
        r[i]      = d[i] * Q[i];              /* what calcramigo_ delivers */
        cost_lsq += (d[i] * Q[i]) * (d[i] * Q[i]);
        cost_llk += (d[i] / Q[i]) * (d[i] / Q[i]);
    }

    printf("sum(r^2)  = %.10g\n", cost_lsq);   /* == cost_lsq by construction */
    printf("cost_lsq  = %.10g\n", cost_lsq);
    printf("cost_llk  = %.10g\n\n", cost_llk);

    /* 1. lsq convention: consistent -> must NOT warn */
    if (warns(cost_lsq, r, M)) {
        printf("FAIL: warns on lsq, which is consistent (false positive)\n");
        failures++;
    } else {
        printf("ok  : does not warn on lsq (consistent)\n");
    }

    /* 2. llk convention: inconsistent -> MUST warn */
    if (!warns(cost_llk, r, M)) {
        printf("FAIL: does NOT warn on llk, which is exactly the case to catch\n");
        failures++;
    } else {
        printf("ok  : warns on llk (inconsistent)\n");
    }

    /* 3. a small additive constant must NOT trigger the warning: the Gaussian
     *    log-likelihood carries a normalisation term, and the point is not to
     *    shout about that. */
    if (warns(cost_lsq * 1.02, r, M)) {
        printf("FAIL: warns on a mere 2%% difference (too sensitive)\n");
        failures++;
    } else {
        printf("ok  : tolerates a 2%% difference\n");
    }

    /* 4. parPE's 1/2 factor (0.5*sum(r^2)) SHOULD warn through this path: the
     *    Hessian is corrected separately there, but for nl2sol it is a different
     *    convention and it had better know. */
    if (!warns(0.5 * cost_lsq, r, M)) {
        printf("FAIL: does not warn on 0.5*sum(r^2)\n");
        failures++;
    } else {
        printf("ok  : warns on 0.5*sum(r^2)\n");
    }

    printf("\n%d failures\n", failures);
    return failures != 0;
}
