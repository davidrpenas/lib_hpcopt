/* validation/test_shade_np0.c -- block 1np, ctest test_shade_np0.
 *
 * HPCOPT_SHADE_NP0 (src/method_module/shade_np0.c), EXPERIMENTAL: the initial
 * population of the method shade from the environment instead of 18*nvar.
 * The parser takes a decimal integer from 4 to 1e9 and nothing else; the setup
 * read applies it to shade only, refuses an invalid value for shade with
 * ERROR[68] and exit code 68 (in a child), and for another method says once on
 * stdout that it ignores the variable; unset, the query says "no override" and
 * the merged results get no shade_np0. Links the shipped shade_np0.c alone. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <sys/wait.h>

#include <structure_paralleltestbed.h>
#include "shade_np0.h"

static int checks = 0, failures = 0;
#define CHECK(cond, ...)                                                      \
    do {                                                                      \
        checks++;                                                             \
        if (!(cond)) { failures++; printf("FAIL: "); printf(__VA_ARGS__); printf("\n"); } \
    } while (0)

static experiment_total g_exp;
static experiment_method_ScatterSearch g_method;

static void method(const char *name)
{
    memset(&g_exp, 0, sizeof g_exp);
    memset(&g_method, 0, sizeof g_method);
    g_method.eSSversion = (char *) name;
    g_exp.methodScatterSearch = &g_method;
    g_exp.execution.idp = 0;
}

static char g_out[4096];

/* hpcopt_shade_np0_refresh in a child with HPCOPT_SHADE_NP0=value (NULL: unset):
   its exit status (0 when it returned), and its stdout+stderr in g_out. */
static int refresh_in_child(const char *value)
{
    int fd[2], status = -1;
    ssize_t got, n = 0;
    pid_t pid;
    if (pipe(fd) != 0) return -1;
    fflush(stdout); fflush(stderr);
    pid = fork();
    if (pid == 0) {
        close(fd[0]);
        dup2(fd[1], 1);
        dup2(fd[1], 2);
        if (value) setenv("HPCOPT_SHADE_NP0", value, 1); else unsetenv("HPCOPT_SHADE_NP0");
        hpcopt_shade_np0_refresh(&g_exp);
        fflush(stdout); fflush(stderr);
        _exit(0);
    }
    close(fd[1]);
    while ((got = read(fd[0], g_out + n, sizeof g_out - 1 - (size_t) n)) > 0) n += got;
    g_out[n] = '\0';
    close(fd[0]);
    waitpid(pid, &status, 0);
    return WIFEXITED(status) ? WEXITSTATUS(status) : -1;
}

int main(void)
{
    static const char *good[] = { "4", "100", "0100", "2088", "1000000000" };
    static const int   goodv[] = { 4, 100, 100, 2088, 1000000000 };
    static const char *bad[] = { "", "0", "1", "3", "-5", "+5", " 100", "100 ", "1.5", "1e2",
                                 "abc", "10a", "1000000001", "99999999999999999999999" };
    size_t i;
    int v, np0;

    /* the parser */
    for (i = 0; i < sizeof good / sizeof good[0]; i++) {
        v = -1;
        CHECK(hpcopt_shade_np0_parse(good[i], &v) == 1 && v == goodv[i],
              "\"%s\" parses as %d (got %d)", good[i], goodv[i], v);
    }
    for (i = 0; i < sizeof bad / sizeof bad[0]; i++)
        CHECK(hpcopt_shade_np0_parse(bad[i], &v) == 0, "\"%s\" is refused", bad[i]);
    CHECK(hpcopt_shade_np0_parse(NULL, &v) == 0, "NULL is refused");

    /* unset: no override, nothing recorded */
    method("shade");
    unsetenv("HPCOPT_SHADE_NP0");
    hpcopt_shade_np0_refresh(&g_exp);
    np0 = -1;
    CHECK(hpcopt_shade_np0_(&np0) == 0 && np0 == -1, "unset: the query says no override and leaves np0 alone");
    CHECK(hpcopt_shade_np0_applied() == 0, "unset: no shade_np0 for the merged results");

    /* a valid value, for shade */
    setenv("HPCOPT_SHADE_NP0", "100", 1);
    hpcopt_shade_np0_refresh(&g_exp);
    unsetenv("HPCOPT_SHADE_NP0");          /* read ONCE, at setup: a later change does nothing */
    CHECK(hpcopt_shade_np0_(&np0) == 1 && np0 == 100, "HPCOPT_SHADE_NP0=100: shade gets 100 (%d)", np0);
    CHECK(hpcopt_shade_np0_applied() == 100, "and the merged results record shade_np0 = 100");

    /* another method: ignored, and said */
    method("coshade");
    CHECK(refresh_in_child("100") == 0 && strstr(g_out, "WARNING: HPCOPT_SHADE_NP0 is set (\"100\") and ignored:")
          && strstr(g_out, "(this run: coshade)"), "coshade: ignored, with a WARNING line naming the method: %s", g_out);
    CHECK(refresh_in_child("abc") == 0, "coshade: even an invalid value is not refused -- it does nothing there");
    method("saCeSS");
    g_exp.execution.idp = 1;               /* off rank 0: silent, as on a worker */
    setenv("HPCOPT_SHADE_NP0", "100", 1);
    hpcopt_shade_np0_refresh(&g_exp);
    unsetenv("HPCOPT_SHADE_NP0");
    np0 = -1;
    CHECK(hpcopt_shade_np0_(&np0) == 0 && np0 == -1, "saCeSS: the query says no override");

    /* an invalid value, for shade: ERROR[68], exit code 68 */
    method("shade");
    for (i = 0; i < sizeof bad / sizeof bad[0]; i++) {
        int rc = refresh_in_child(bad[i]);
        CHECK(rc == 68 && strstr(g_out, "ERROR[68]: HPCOPT_SHADE_NP0 is not a valid initial population for shade.")
              && strstr(g_out, "must be a decimal integer from 4 to 1000000000"),
              "shade with HPCOPT_SHADE_NP0=\"%s\": ERROR[68], exit 68 (rc %d): %s", bad[i], rc, g_out);
    }
    CHECK(refresh_in_child("100") == 0 && g_out[0] == '\0', "shade with a valid value: no message at setup");

    printf("%s: test_shade_np0: %d checks, %d failed\n", failures ? "FAIL" : "ok  ", checks, failures);
    return failures ? 1 : 0;
}
