/* validation/test_misqp_io_guard.c -- block 1mq.
 *
 * MISQP'S OWN DIAGNOSTICS MUST NOT END THE RUN. lib/misqp/gnu/libmisqp.so (GCC
 * 4.4.7, no source) cannot do Fortran I/O against this libgfortran: every I/O
 * statement inside it ends the process with a libgfortran runtime error, exit
 * code 2 (internal note 2026-09-12-misqp). Its QP solver QL prints its error
 * messages whatever RUN_MISQP's iprint says, and on NIST hahn1 and kirby2 one
 * misqp local search took the whole run down that way. misqp_io_guard.c points
 * the library's own GOT slots of the eight libgfortran I/O entry points at
 * no-ops before the first MISQP call.
 *
 * QL is called directly, with a working array far too short: its first check
 * prints "*** ERROR (QL): LWAR too small!" (iprint > 0) and returns IFAIL. In a
 * child without the guard the process dies with exit code 2 -- the defect, shown
 * on the shipped library; in a child with it QL returns its failure code, the
 * statement is counted as dropped, all eight slots are rewritten, the warning is
 * printed once however often it is asked for, and the program's own Fortran I/O
 * (test_misqp_io_own.f90, compiled by this compiler) still prints.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <sys/wait.h>
#include "misqp_io_guard.h"

/* QL of the MISQP library (Schittkowski's interface), and the program's own Fortran I/O */
void ql_(int *m, int *me, int *mmax, int *n, int *nmax, int *mnn, double *c, double *d, double *a, double *b,
         double *xl, double *xu, double *x, double *u, double *eps, int *mode, int *iout, int *ifail, int *iprint,
         double *war, int *lwar, int *iwar, int *liwar);
void own_fortran_write_(void);

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

/* min x1^2 + x2^2 - x1 - x2 on [-10, 10]^2, no constraint, LWAR = 1 */
static int call_ql(void)
{
    int m = 0, me = 0, mmax = 1, n = 2, nmax = 2, mnn = 4, mode = 1, iout = 6, ifail = -99, iprint = 1;
    int lwar = 1, liwar = 2, iwar[2] = { 0, 0 };
    double c[4] = { 2.0, 0.0, 0.0, 2.0 }, d[2] = { -1.0, -1.0 }, a[2] = { 0.0, 0.0 }, b[1] = { 0.0 };
    double xl[2] = { -10.0, -10.0 }, xu[2] = { 10.0, 10.0 }, x[2] = { 0.0, 0.0 }, u[4], eps = 1e-12, war[1];
    ql_(&m, &me, &mmax, &n, &nmax, &mnn, c, d, a, b, xl, xu, x, u, &eps, &mode, &iout, &ifail, &iprint,
        war, &lwar, iwar, &liwar);
    return ifail;
}

/* a child: fn's stdout+stderr into buf, its exit status returned */
static int run_child(void (*fn)(void), char *buf, size_t len)
{
    int p[2], status = 0;
    size_t used = 0;
    ssize_t k;
    pid_t pid;
    if (pipe(p) != 0) return -1;
    fflush(stdout);
    pid = fork();
    if (pid == 0) {
        close(p[0]);
        dup2(p[1], 1); dup2(p[1], 2);
        fn();
        fflush(stdout); fflush(stderr);
        _exit(0);
    }
    close(p[1]);
    while (used + 1 < len && (k = read(p[0], buf + used, len - 1 - used)) > 0) used += (size_t) k;
    buf[used] = '\0';
    close(p[0]);
    waitpid(pid, &status, 0);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

static void child_unguarded(void)
{
    (void) call_ql();
    printf("QL returned\n");
}

static void child_guarded(void)
{
    int ifail;
    misqpioguard_();
    misqpioguard_();                        /* idempotent */
    ifail = call_ql();
    printf("QL returned ifail=%d slots=%d dropped=%ld\n", ifail, misqp_io_guard_slots(), misqp_io_dropped());
    fflush(stdout);
    misqpioreport_();
    misqpioreport_();                       /* once per process */
    own_fortran_write_();
}

int main(void)
{
    char out[8192];
    int rc, ifail = -99, slots = -1;
    long dropped = -1;
    const char *p;

    rc = run_child(child_unguarded, out, sizeof out);
    CHECK(rc == 2 && strstr(out, "Fortran runtime error") != NULL && strstr(out, "QL returned") == NULL,
          "without the guard QL's message ends the process with a libgfortran runtime error, exit 2 (rc %d): %.300s",
          rc, out);
    if (rc == 2) printf("ok  : without the guard: the library's own WRITE ends the process (exit 2), as measured\n");

    rc = run_child(child_guarded, out, sizeof out);
    p = strstr(out, "QL returned ifail=");
    if (p) sscanf(p, "QL returned ifail=%d slots=%d dropped=%ld", &ifail, &slots, &dropped);
    CHECK(rc == 0 && p != NULL, "with the guard QL returns and the process goes on (rc %d): %.300s", rc, out);
    CHECK(ifail != 0 && ifail != -99, "with the guard QL reports its failure code (IFAIL %d)", ifail);
    CHECK(slots == 8, "the guard rewrote the library's eight I/O slots (%d)", slots);
    CHECK(dropped >= 1, "the statement is counted as dropped (%ld)", dropped);
    {
        int n = 0;
        const char *q = out;
        while ((q = strstr(q, "WARNING: misqp:")) != NULL) { n++; q++; }
        CHECK(n == 1, "the warning is printed once per process (%d)", n);
    }
    CHECK(strstr(out, "own fortran io ok") != NULL, "the program's own Fortran I/O still prints: %.300s", out);
    if (failures == 0)
        printf("ok  : with the guard: QL returns IFAIL %d, %ld statement(s) dropped, 8 slots rewritten, one warning, "
               "the program's own Fortran I/O intact\n", ifail, dropped);

    printf("%s: %d checks, %d failed\n", failures ? "FAILED" : "PASSED", checks, failures);
    return failures ? 1 : 0;
}
