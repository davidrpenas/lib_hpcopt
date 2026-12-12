/* fidesc clock (P1d Task 7): time.time() as fides 0.8.2 reads it in _reset (minimize.py:377)
 * and check_continue (:926), and the `clock` data test hook (contract P1d-9, P1d-14, §2.6,
 * §2.8; decision P1d-D12). The bits of the time are never compared with fides' (P1d-D12):
 * the L1 tests give both sides the same scripted sequence. */
#include <stdint.h>
#include <string.h>
#include <time.h>

#include "fidesc.h"
#include "fidesc_internal.h"

#define CLOCK_SCRIPT_MAX 64

/* The script of the clock hook: _Thread_local storage in the file that uses it, as every
 * data hook (contract §2.8). clock_len == 0: off, the real clock. */
static _Thread_local double clock_script[CLOCK_SCRIPT_MAX];
static _Thread_local int clock_len, clock_next;

double fx_clock_now(void)
{
    struct timespec ts = {0, 0};
    int64_t ns;
    double t;

    if (clock_len > 0) {
        t = clock_script[clock_next];
        if (clock_next < clock_len - 1)  /* once exhausted, the last value repeats */
            clock_next++;
        return t;
    }
    /* CPython 3.12 time.time() (Python/pytime.c): CLOCK_REALTIME as an integer count of
     * nanoseconds, then _PyTime_AsSecondsDouble: a whole number of seconds converts the
     * integer quotient, anything else (double) ns / 1e9. */
    (void) clock_gettime(CLOCK_REALTIME, &ts);
    ns = (int64_t) ts.tv_sec * 1000000000 + (int64_t) ts.tv_nsec;
    if (ns % 1000000000 == 0)
        return (double) (ns / 1000000000);
    return (double) ns / 1e9;
}

int fx_test_clock_script(int n, const double *t)
{
    if (t == NULL || n == 0) {
        clock_len = clock_next = 0;
        return FIDES_OK;
    }
    if (n < 0 || n > CLOCK_SCRIPT_MAX)
        return FIDES_ERR_VALUE;          /* nothing changed */
    memcpy(clock_script, t, (size_t) n * sizeof(double));
    clock_len = n;
    clock_next = 0;
    return FIDES_OK;
}

void fx_clock_hook_reset(void)
{
    clock_len = clock_next = 0;
}
