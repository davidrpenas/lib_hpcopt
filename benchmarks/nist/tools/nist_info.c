/* nist_info.c -- the build-time oracle the input generator reads.
 *
 * tools/gen_nist_inputs.py has to write a <dim>, an <lb> and an <ub> into every
 * generated input, because the XML validator counts lb/ub against dim while it
 * parses -- long before setup_nist_benchmark replaces all three from the C API.
 * Those three numbers are properties of the certified problem and of nothing
 * else, so they are not typed into the generator: they are read from the same
 * seam the library itself calls, at generation time, through this program.
 *
 * It is deliberately NOT part of the CORE binary and deliberately not in
 * the top level of benchmarks/nist -- the Makefile sweeps that directory into
 * SRC with a wildcard, and a second main() there would break the link. It lives under tools/ and is built
 * by `make nist-info` into bin/nist_info, which is a build product like every
 * other executable in bin/.
 *
 * Output: one line per problem, fields separated by single spaces,
 *
 *     <id> <name> <n> <m> <lb_0..lb_n-1> <ub_0..ub_n-1> <b0_0..b0_n-1> <fbst>
 *
 * with every double written as %.17g, which is the round-trip width of a
 * binary64: the generator can therefore put the lexeme it reads straight into
 * the input file and the bytes the library later parses name the very same
 * double the port holds. No id argument prints all of them, in id order; an
 * argument list prints those ids.
 *
 * Exit 0 on success, 1 if the seam refuses an id or a buffer cannot be had --
 * the generator treats anything but 0 as fatal, because an input written from
 * a half-answer would be a plausible-looking file with the wrong box in it.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "nist/nist_capi.h"

static int print_one(int id)
{
    int n = 0, m = 0;
    const char *name = NULL;
    double fbst = 0.0;
    double *lb = NULL, *ub = NULL, *b0 = NULL;
    int j;

    if (nist_c_info(id, &n, &m, &name, &fbst) != 0 || n <= 0 || name == NULL) {
        fprintf(stderr, "nist_info: nist_c_info refused id %d\n", id);
        return 1;
    }
    lb = (double *) malloc((size_t) n * sizeof(double));
    ub = (double *) malloc((size_t) n * sizeof(double));
    b0 = (double *) malloc((size_t) n * sizeof(double));
    if (lb == NULL || ub == NULL || b0 == NULL) {
        fprintf(stderr, "nist_info: out of memory for id %d\n", id);
        free(lb); free(ub); free(b0);
        return 1;
    }
    /* b0 is NIST start 1 (which = 0). The generator does NOT write it into the
     * inputs -- setup_nist_benchmark pushes both start points itself -- but it
     * is printed here so that a reader of the generated file, or a later task
     * that wants an explicit <point>, has the number from the same source. */
    if (nist_c_bounds(id, lb, ub) != 0 || nist_c_start(id, 0, b0) != 0) {
        fprintf(stderr, "nist_info: bounds or start point refused for id %d\n", id);
        free(lb); free(ub); free(b0);
        return 1;
    }

    printf("%d %s %d %d", id, name, n, m);
    for (j = 0; j < n; j++) printf(" %.17g", lb[j]);
    for (j = 0; j < n; j++) printf(" %.17g", ub[j]);
    for (j = 0; j < n; j++) printf(" %.17g", b0[j]);
    printf(" %.17g\n", fbst);

    free(lb); free(ub); free(b0);
    return 0;
}

int main(int argc, char **argv)
{
    int total = nist_c_num_problems();
    int k, id, bad = 0;

    if (total <= 0) {
        fprintf(stderr, "nist_info: nist_c_num_problems() returned %d\n", total);
        return 1;
    }
    if (argc == 1) {
        for (id = 1; id <= total; id++)
            if (print_one(id) != 0) bad = 1;
        return bad;
    }
    for (k = 1; k < argc; k++) {
        id = atoi(argv[k]);
        if (id < 1 || id > total) {
            fprintf(stderr, "nist_info: id %s is outside 1..%d\n", argv[k], total);
            bad = 1;
            continue;
        }
        if (print_one(id) != 0) bad = 1;
    }
    return bad;
}
