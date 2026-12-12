/* validation/test_generator_natural_main.c -- block 1na. Builds the experiment
   test_generator_natural.f90 draws from and runs it: the pointer goes in as the
   address of exp1, which is how the solver interface calls every method. */
#include <stdio.h>
#include <stdlib.h>
#include <structure_paralleltestbed.h>
#include <common_solver_operations.h>
#include "sampling_space.h"

void printtranslationmassage(void) { }
void generator_case(void *exp1, int *nvar, int *ndiverse, const double *lb, const double *ub, int *fails);
void generator_case_log(void *exp1, int *nvar, int *ndiverse, int *fails);

int main(void)
{
    /* PLANG-like negative bound, B3's [0, 1e-7], a positive four-decade box, BBOB */
    double lb[4] = { -5.0, 0.0, 1e-3, -5.0 }, ub[4] = { 3.0, 1e-7, 10.0, 5.0 };
    int nvar = 4, ndiverse = 2000, fails = 0;
    experiment_total *exp = (experiment_total *) calloc(1, sizeof *exp);

    exp->test._log = 1;
    exp->test.bench.dim = nvar;
    exp->test.bench.min_dom = lb;
    exp->test.bench.max_dom = ub;
    exp->execution.idp = 1;
    hpcopt_setup_sampling_space(exp);
    generator_case(exp, &nvar, &ndiverse, lb, ub, &fails);
    printf("%s: create_init_solutions draws in the sampling box and hands back natural points (%d failure%s)\n",
           fails ? "FAIL" : "ok  ", fails, fails == 1 ? "" : "s");
    hpcopt_sampling_free(exp->test.bench.sampling);
    exp->test.bench.sampling = NULL;   /* the next setup frees what it finds there */

    /* <log_search> 1: the same draws stay in the sampling space (ScatterSearch, no local search) */
    {
        static experiment_method_ScatterSearch m;
        static char version[] = "ScatterSearch";
        int fails_log = 0;
        m.eSSversion = version;
        exp->methodScatterSearch = &m;
        exp->test.log_search = 1;
        exp->test.local_search = 0;
        hpcopt_setup_sampling_space(exp);
        generator_case_log(exp, &nvar, &ndiverse, &fails_log);
        printf("%s: with <log_search> 1 create_init_solutions keeps every draw in the sampling box (%d failure%s)\n",
               fails_log ? "FAIL" : "ok  ", fails_log, fails_log == 1 ? "" : "s");
        hpcopt_sampling_free(exp->test.bench.sampling);
        fails += fails_log;
    }
    free(exp);
    return fails != 0;
}
