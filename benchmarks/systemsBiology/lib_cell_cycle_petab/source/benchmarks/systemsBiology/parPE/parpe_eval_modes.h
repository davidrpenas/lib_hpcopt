#ifndef PARPE_EVAL_MODES_H
#define PARPE_EVAL_MODES_H

/*
 * What the caller of a PEtab/parPE evaluation wants computed.
 *
 * These are the values the library has always used in PARPE_OPTION_SOLVE.
 * cost_eval_petab() in benchmark_functions_SystemBiology.c decodes the
 * environment variable once and passes the mode down to eval_cost_PL_* as an
 * argument; the five eval_cost_PL_* then test the mode against these names
 * instead of against bare literals, so that the two sides of the call cannot
 * drift apart.
 *
 * The mode decides how much work the evaluation does: only in GRADIENT mode is
 * a non-empty gradient vector handed to parPE, and only then does parPE turn on
 * the AMICI sensitivity solve (multiConditionProblem.cpp:
 * setSensitivityOptions(!gradient.empty())).
 *
 * src/method_module/benchmark_cellcycle_petab_dl.c, which lives in the
 * lib_hpcopt tree and is compiled separately from this one, selects the same
 * modes by writing "0"/"1"/"2" into PARPE_OPTION_SOLVE; the numbers there are
 * the numbers here.
 */
#define PARPE_EVAL_GRADIENT  0
#define PARPE_EVAL_COST      1
#define PARPE_EVAL_RESIDUALS 2

#endif /* PARPE_EVAL_MODES_H */
