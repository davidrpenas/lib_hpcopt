/* validation/test_shade_natural_main.c -- block 1na. The experiment the SHADE
   kernel under test runs on: lb = (1, 1), ub = (1000, 1000), <log_scale> 1, so a
   kernel that still mutated in the log box would do so here. */
#include <stdio.h>
#include <stdlib.h>
#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include "sampling_space.h"
int evaluating_processes(experiment_total *exp) { (void) exp; return 1; }
void printtranslationmassage(void) { }
void shade_natural_case(void *exp1, int *fails);
void shade_archive_case(void *exp1, int *fails);
int main(int argc, char **argv)
{
    double lb[2] = { 1.0, 1.0 }, ub[2] = { 1000.0, 1000.0 };
    int fails = 0, afails = 0;
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);
    exp->test._log = 1; exp->test.bench.dim = 2;
    exp->test.bench.min_dom = lb; exp->test.bench.max_dom = ub; exp->execution.idp = 1;
    hpcopt_setup_sampling_space(exp);
    shade_natural_case(exp, &fails);
    printf("%s: %s combine_shade mutates and bounds in natural coordinates (%d failure%s)\n",
           fails ? "FAIL" : "ok  ", argc > 1 ? argv[1] : "kernel", fails, fails == 1 ? "" : "s");
    shade_archive_case(exp, &afails);
    printf("%s: %s combine_shade takes its second donor from a natural archive too (%d failure%s)\n",
           afails ? "FAIL" : "ok  ", argc > 1 ? argv[1] : "kernel", afails, afails == 1 ? "" : "s");
    hpcopt_sampling_free(exp->test.bench.sampling); free(exp);
    return (fails + afails) != 0;
}
