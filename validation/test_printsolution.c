/* Layer-1b: the lines output.c writes into the logfile.
 *
 * O7. XSOLUTION printed every coordinate with ONE conversion, "%0.15f", and
 * handed it TWO arguments: the rank and the coordinate. On the x86-64 SysV ABI
 * that reads correctly by accident -- integers and doubles travel in separate
 * register files, so %0.15f took the first floating-point vararg, which is the
 * coordinate. The line has always looked right, on this machine. It is still
 * undefined behaviour and it is not true of every ABI, so the RED for that
 * defect is the compiler (see the -Werror=format step of this block), not the
 * output.
 *
 * What this test pins down is the line itself, which no other test in the suite
 * reads: SOLUTION[<idp>] carries the rank, XSOLUTION carries dim numbers and
 * exactly dim numbers, they are the vector in order, and the rank is not one of
 * them. A "fix" that dropped the wrong argument, or that added a %d to consume
 * the rank, would pass the compiler and fail here.
 *
 * O8. The SECOND case is printadaptation_, and it is the same family one level
 * up: the definition took FIVE parameters while
 * src/method_module_fortran/eSS/parallelscattersearchfunctions.f90:399 has
 * always called it with TEN. The surplus five -- gsolver, mt_str, size_dim_de,
 * de_f, de_cr, in that order at this call site -- travelled in registers the
 * callee never read, so nothing crashed and nothing was logged either: the DE
 * parameters an adaptation had just swapped into the slave never reached
 * logfile_id<N>. A prototype cannot catch it (the caller is Fortran) and the
 * compiler cannot either (the call is in another language). Only the written
 * line can, so this test calls printadaptation_ with all ten arguments and
 * reads the five values back out of the file.
 *
 * O9. The two master printers the same change (11d7242) touched,
 * printadaptationmaster_ (an accepted and a rejected request) and
 * printdesadaptationmaster_, take the five DE parameters in ANOTHER order:
 * gsolver, size_dim_de, de_f, de_cr, mt_str. No run of the gate reaches them
 * (the saCeSS master does not adapt on BBOB f1 within its budgets), so they
 * are driven here too, on rank 0, into logfile_id0.
 *
 * The REAL entry points are driven, through a hand-built experiment_total: they
 * need test.output, test.log_output, test.bench.dim and execution.idp and touch
 * nothing else. src/output/output.c is linked with
 * --unresolved-symbols=ignore-all on purpose -- the translation unit reaches
 * HDF5, JSON, the benchmarks and MPI, none of which these entry points call,
 * and a test that had to link all of that would be a build, not a unit test.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <structure_paralleltestbed.h>

void printsolution_(void *exp1_, double *xbest, double *fbest);

/* Ten parameters -- the number the Fortran has always passed. Mind the order:
 * printadaptation_ takes gsolver, mt_str, size_dim_de, de_f, de_cr, which is
 * NOT the gsolver, size_dim_de, de_f, de_cr, mt_str of the two master
 * printers. */
void printadaptation_(void *exp1_, double *balance, int *dim, int *counter,
                      double *time, int *gsolver, int *mt_str, int *size_dim_de,
                      double *de_f, double *de_cr);

void printadaptationmaster_(void *exp1_, int *origin, int *dest, double *balance, int *dim,
                            int *counter, int *accept, int *adap, double *time, int *gsolver,
                            int *size_dim_de, double *de_f, double *de_cr, int *mt_str);
void printdesadaptationmaster_(void *exp1_, int *origin, int *dest, double *balance, int *dim,
                               int *counter, double *time, int *gsolver, int *size_dim_de,
                               double *de_f, double *de_cr, int *mt_str);

static int dump(const char *path)
{
    char line[8192];
    FILE *f = fopen(path, "r");

    if (f == NULL) return 1;
    while (fgets(line, sizeof(line), f) != NULL) fputs(line, stdout);
    fclose(f);
    return 0;
}

int main(int argc, char **argv)
{
    experiment_total exp;
    double x[3] = { 1.5, -2.25, 0.125 };
    double fx   = -4.0625;
    /* every one of these is an exact binary fraction, so %.17g prints it in
     * full and the assertions can compare text */
    double balance = 0.75, cputime = 2.5, de_f = 0.625, de_cr = 0.9375;
    int dim = 13, counter = 4, gsolver = 2, mt_str = 3, size_dim_de = 11;
    char path[1024];
    char apath[1024];
    char mpath[1024];
    int origin = 2, dest = 1, accept = 1, adap = 1;

    if (argc < 2) {
        fprintf(stderr, "usage: test_printsolution <dir>\n");
        return 2;
    }
    snprintf(path, sizeof(path), "%s/logfile_id7", argv[1]);
    remove(path);

    memset(&exp, 0, sizeof(exp));
    exp.test.output     = 1;
    exp.test.log_output = path;
    exp.test.bench.dim  = 3;
    exp.execution.idp   = 7;

    printsolution_(&exp, x, &fx);

    if (dump(path) != 0) {
        fprintf(stderr, "printsolution_ wrote no logfile at %s\n", path);
        return 1;
    }

    /* --- the adaptation line, on its own rank and its own file --- */
    printf("=== ADAPTATION ===\n");
    snprintf(apath, sizeof(apath), "%s/logfile_id1", argv[1]);
    remove(apath);
    exp.test.log_output = apath;
    exp.execution.idp   = 1;

    printadaptation_(&exp, &balance, &dim, &counter, &cputime,
                     &gsolver, &mt_str, &size_dim_de, &de_f, &de_cr);

    if (dump(apath) != 0) {
        fprintf(stderr, "printadaptation_ wrote no logfile at %s\n", apath);
        return 1;
    }

    /* --- the two master printers, on rank 0 and its own file --- */
    printf("=== MASTER ADAPTATION ===\n");
    snprintf(mpath, sizeof(mpath), "%s/logfile_id0", argv[1]);
    remove(mpath);
    exp.test.log_output = mpath;
    exp.execution.idp   = 0;

    printadaptationmaster_(&exp, &origin, &dest, &balance, &dim, &counter, &accept, &adap,
                           &cputime, &gsolver, &size_dim_de, &de_f, &de_cr, &mt_str);
    accept = 0;
    printadaptationmaster_(&exp, &origin, &dest, &balance, &dim, &counter, &accept, &adap,
                           &cputime, &gsolver, &size_dim_de, &de_f, &de_cr, &mt_str);
    printdesadaptationmaster_(&exp, &origin, &dest, &balance, &dim, &counter, &cputime,
                              &gsolver, &size_dim_de, &de_f, &de_cr, &mt_str);

    if (dump(mpath) != 0) {
        fprintf(stderr, "the master printers wrote no logfile at %s\n", mpath);
        return 1;
    }
    return 0;
}
