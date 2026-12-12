/* validation/test_system_clock_main.c -- block 1at, with test_system_clock.f90.
 *
 * THE CLOCK THE SEQUENTIAL METHODS TIME THEMSELVES WITH. ScatterSearch and shade
 * compute cputime1 -- the time they compare with <maxtime>, write as their
 * convergence times and totaltime, and on which shade's LPSR schedule runs --
 * as (clock_stop - clock_start) / clock_rate from gfortran's SYSTEM_CLOCK. With
 * default (4-byte) integers that count is CLOCK_MONOTONIC in milliseconds,
 * folded at 2^31: it wraps every 24.86 days of the node's uptime, and a run
 * that straddled a wrap timed itself backwards from then on (cputime1 < 0).
 * With 8-byte integers the count is CLOCK_MONOTONIC in nanoseconds and does
 * not wrap for 292 years. This test pins what both readings are on the
 * gfortran that builds the binary:
 *
 *   - kind 8: a rate of at least a microsecond, and count / rate within 2 ms of
 *     CLOCK_MONOTONIC -- the clock the anytime record starts from right after
 *     the method's SYSTEM_CLOCK(count=clock_start) (hpcopt_anytime_clock_start_)
 *     and the one ls_budget.c reads in the sequential build. Both sides of
 *     cputime1 and the record's time are then one clock;
 *   - kind 4: a rate of 1000 and count == CLOCK_MONOTONIC ms modulo 2^31, i.e.
 *     the wrap the kind-8 declarations in scattersearch.f90 and shade.f90 are
 *     there to avoid (the suite block asserts those declarations).
 *
 *   gfortran -c test_system_clock.f90 && gcc test_system_clock_main.c test_system_clock.o -lgfortran
 */
#include <stdio.h>
#include <stdint.h>
#include <time.h>

void sysclock_k8(int64_t *count, int64_t *rate);
void sysclock_k4(int64_t *count, int64_t *rate);

static int checks = 0, failures = 0;

static void ok(int cond, const char *what)
{
    checks++;
    printf("%-4s: %s\n", cond ? "ok" : "FAIL", what);
    if (!cond) failures++;
}

static double monotonic(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double) ts.tv_sec + 1.0e-9 * (double) ts.tv_nsec;
}

int main(void)
{
    int64_t c8, r8, c4, r4;
    double before, after, t8, ms, folded;
    const double wrap_ms = 2147483648.0;          /* 2^31 milliseconds = 24.86 days */

    before = monotonic();
    sysclock_k8(&c8, &r8);
    after = monotonic();
    t8 = (r8 > 0) ? (double) c8 / (double) r8 : -1.0;
    printf("      kind 8: count_rate %lld, count %lld = %.6f s; CLOCK_MONOTONIC %.6f .. %.6f s\n",
           (long long) r8, (long long) c8, t8, before, after);
    ok(r8 >= 1000000, "kind-8 SYSTEM_CLOCK resolves at least a microsecond");
    ok(t8 >= before - 0.002 && t8 <= after + 0.002,
       "kind-8 SYSTEM_CLOCK is CLOCK_MONOTONIC: the method's cputime1 and the anytime record's time "
       "are one clock");

    before = monotonic();
    sysclock_k4(&c4, &r4);
    after = monotonic();
    ms = 0.5 * (before + after) * 1000.0;
    folded = ms - wrap_ms * (double) (long long) (ms / wrap_ms);
    printf("      kind 4: count_rate %lld, count %lld; CLOCK_MONOTONIC %.0f ms, %.0f ms modulo 2^31 "
           "(this node's monotonic clock has wrapped a default-integer count %lld time(s))\n",
           (long long) r4, (long long) c4, ms, folded, (long long) (ms / wrap_ms));
    ok(r4 == 1000, "kind-4 SYSTEM_CLOCK counts milliseconds");
    ok((double) c4 >= folded - 2.0 - 1000.0 * (after - before) && (double) c4 <= folded + 2.0,
       "kind-4 SYSTEM_CLOCK is CLOCK_MONOTONIC in ms folded at 2^31: it wraps every 24.86 days of uptime");

    printf("%s: test_system_clock: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
