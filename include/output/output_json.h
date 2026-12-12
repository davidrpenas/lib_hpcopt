#ifndef OUTPUT_JSON_H
#define OUTPUT_JSON_H

/*
 * ============================================================================
 *  JSON output for lib_hpcopt  --  the text twin of the HDF5 output.
 * ----------------------------------------------------------------------------
 *  Enabled by <json_output>1</json_output> in the input (or HPCOPT_JSON=1 in
 *  the environment, exactly as <hdf5_output> falls back to HPCOPT_HDF5). When
 *  disabled every entry point below is a cheap no-op.
 *
 *  Per MPI process a file  part_id<idp>.json  is written ONCE, at the end of
 *  the run, from a buffer this module fills as the run proceeds. It carries the
 *  same information as part_id<idp>.h5:
 *
 *    {
 *      "idp": <int>, "is_master": 0|1,
 *      "run": { "benchmark_type", "dim", "VTR", "VTR_default",
 *               "max_eval", "maxtime", "n_run" },
 *      "convergence": { "time": [], "fx": [], "n_eval": [] },
 *      "best": { "fx", "time", "n_eval", "x": [] },
 *      "anytime": { "time": [], "n_eval": [], "fx": [] }   (or null: see
 *                 src/output/anytime.c -- every new best at the moment it was
 *                 evaluated; null on a problem with nonlinear constraints),
 *      "csv": { "convergence": {col: []}, "gantt": {...},
 *               "hyper_gantt": {...}, "percentage": {...} },
 *      "log": "<the logfile, verbatim>"
 *    }
 *
 *  When the run ends, rank 0 folds every part it finds into results.json and
 *  removes the ones it folded:
 *
 *    {
 *      "format": "hpcopt-results/1",
 *      "run":    { the configuration: benchmark_type, dim, VTR, VTR_default,
 *                  max_eval, maxtime, n_run, seed, method, local_solver,
 *                  input_file, output_dir, nproc, log_scale, translation },
 *      "global": { the run's answer, reduced over every process:
 *                  fx, x, n_eval, time, time_vtr, iterations, totaltime,
 *                  fail_evals },
 *      "num_workers": <int>,
 *      "workers": [ <the parts, spliced in verbatim> ]
 *    }
 *
 *  results.h5 gains the same two blocks: `run` as root attributes of the
 *  merged file, `global` as a /global group. See output_hdf5.h.

 *  ----------------------------------------------------------------------------
 *  WHERE results.h5 AND results.json DISAGREE, AND WHY. Three places, all of
 *  them a consequence of what the two formats can spell. They are the whole
 *  list: everything else in the two files carries the same value under the same
 *  name, which is what validation/compare_json_h5.py (suite block 1x) checks
 *  field by field. Anything not on this list that differs is a defect.
 *
 *   1. "NO VALUE". The library spells it DBL_MAX, and NaN and the infinities
 *      reach the same places. /global/fx, /global/time_vtr and the convergence
 *      and best datasets are f64, and HDF5 writes DBL_MAX exactly, so THE HDF5
 *      STORES THE RAW DOUBLE and a reader tests it the way printresults_end
 *      does. JSON can spell none of the three, so THE JSON WRITES null. On a
 *      sweep where most runs never reach the target this is the common case,
 *      not a corner.
 *
 *   2. AN ABSENT STRING -- no method block, no local solver, no input path.
 *      THE JSON WRITES null (j_str_or_null). An HDF5 string attribute has no
 *      null, so THE HDF5 WRITES "" (write_str_attr). null opposite "" is the
 *      same absence; null opposite a number is not, and is a defect.
 *
 *   3. /global/x. THE HDF5 CREATES THE DATASET ONLY when bestx_value != NULL
 *      and dim > 0, so an absent best vector is an absent dataset. THE JSON
 *      ALWAYS EMITS THE KEY and puts null in it, because a consumer should not
 *      have to distinguish a missing key from a missing value. Same rule for
 *      "best" and "csv" inside each worker.
 *
 *  AND ONE PLACE THEY DELIBERATELY AGREE, where they could have diverged:
 *  the master convergence rows carry n_eval = -1 IN BOTH (O4). The master of a
 *  saCeSS run evaluates nothing, so its own counter is meaningless on those
 *  rows; the JSON could have written null there and the HDF5 could not, its
 *  n_eval being an i64 dataset. A sentinel both formats can hold was the
 *  cheaper answer -- and no real evaluation count can collide with it. The
 *  run-wide total is /global/n_eval and "global"."n_eval".
 *
 *  THIS MODULE MUST NOT DEPEND ON HDF5. output_hdf5.c is compiled against the
 *  embedded 1.8.12 headers by a special rule in the Makefile, while everything
 *  else in src/output sees the module's 1.12.1 ones; an #include <hdf5.h> here
 *  would compile against the wrong pair of headers and link against the wrong
 *  library. The two formats share their readers through csv_table.h, which
 *  knows about neither.
 *
 *  Encoding rules, identical in the part and in the merged results.json:
 *    * doubles are printed with %.17g, so a parse round-trips the bits;
 *    * DBL_MAX (the library's "no value"), the infinities and NaN become null,
 *      because JSON can spell none of them;
 *    * the counting columns are printed as integers, not as 3.0;
 *    * strings are escaped (", backslash, control characters) and UTF-8 bytes
 *      pass through untouched.
 * ============================================================================
 */

#include <structure_paralleltestbed.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Everything the "run" block and the embedded artifacts need, gathered from
 * experiment_total by jsonout_end. It is a separate struct so that the writer
 * can be driven by a unit test that has no experiment_total to offer: see
 * jsonout_end_for_test below and validation/test_output_json_part.c.
 * Any path may be NULL, which writes an empty object (or null, for the log).
 */
typedef struct {
    const char *benchmark_type;
    int         dim;
    double      VTR;
    double      VTR_default;
    double      max_eval;
    double      maxtime;
    int         n_run;
    const char *csv_convergence;
    const char *csv_gantt;
    const char *csv_hyper_gantt;
    const char *csv_percentage;   /* master only; NULL on the workers */
    const char *logfile;
} jsonout_meta;

/* Enable/disable JSON output explicitly (from the input <json_output> field).
   Call once, early. When the input does not ask for it the environment decides,
   through HPCOPT_JSON=1. */
void jsonout_configure(int on);

/* 1 when JSON output is on. Source of truth: jsonout_configure if it was
   called, otherwise the env var (cached). */
int  jsonout_enabled(void);

/* 1 when JSON output was ASKED for. Unlike jsonout_enabled() this survives
   a write failure, and it is the predicate jsonout_merge runs on -- so it
   is also the one a caller must use to decide whether the merge that did
   or did not happen was complete. */
int  jsonout_requested(void);

/* Directory this process must write its part_id<idp>.json into. Called once per
   run by every rank with the identical directory. It also re-arms the module
   after a run that failed to write, so one bad run in a BBOB sweep does not
   silently take the rest of the sweep with it. */
void jsonout_set_rundir(const char *dir);

/*
 * One convergence point, fed from savehdf5point_ -- the single hook every
 * method and printiteration_/printiterationcess_ already reach. This module
 * keeps its OWN running best and its own improvement test, so it behaves the
 * same whether or not the HDF5 half of that hook is enabled.
 *
 * A row joins the curve only when fx strictly improves on this process' best;
 * the best vector is taken from any call that carries one and is no worse than
 * what is on record, because the two callers arrive with different halves of
 * the same point (value only, or value and vector).
 *
 * `x` is stored as given -- in the solver's translated space. jsonout_end
 * detranslates the copy, which is the same answer because the translation
 * constant does not change inside a run.
 */
void jsonout_record_point(double fx, double t, long n_eval, const double *x, int dim);

/* Write this process' part file and reset. Safe when no point was ever
   recorded: the part is still written, with an empty curve and a null best,
   because a missing part is indistinguishable from a rank that never ran. */
void jsonout_end(experiment_total *exp);

/* Same writer, driven by hand. For validation/test_output_json_part.c only:
   it is what lets the part layout be tested without an experiment_total, an
   MPI rank or a benchmark. */
void jsonout_end_for_test(int idp, const jsonout_meta *meta);

/*
 * Master-only: fold part_id0.json .. part_id<nproc-1>.json from `dir` into
 * dir/results.json, alongside the `run` and `global` blocks above. Call it
 * after the barrier that guarantees every rank has written its part.
 *
 *   * a part that is not there is skipped, not waited for;
 *   * results.json is written ONLY when at least one part went in -- an empty
 *     merged file that looks like a result is worse than no file;
 *   * exactly the parts that went in are unlinked, and only after the file is
 *     closed without error;
 *   * `global` is read from the result struct as updateresultsess_ left it,
 *     so this must be called after the solver has returned;
 *   * DBL_MAX (no evaluable point, VTR never reached) is written as null.
 *
 * Returns the number of parts merged; 0 means nothing was written and nothing
 * was deleted.
 */
int  jsonout_merge(const char *dir, int nproc, const result_solver *global,
                   const experiment_total *exp);

/* Drops the buffered rows, the best vector and the best itself. Called between
   the runs of a BBOB sweep so nothing of run N survives into run N+1.
   jsonout_end calls it after writing. */
void jsonout_reset(void);

#ifdef __cplusplus
}
#endif

#endif /* OUTPUT_JSON_H */
