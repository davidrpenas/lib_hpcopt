#ifndef OUTPUT_HDF5_H
#define OUTPUT_HDF5_H

/*
 * ============================================================================
 *  PROTOTYPE HDF5 output for lib_hpcopt  (runs ALONGSIDE the legacy CSV system)
 * ----------------------------------------------------------------------------
 *  O8. THE INPUT FIELD WINS; THE ENVIRONMENT IS THE FALLBACK.
 *  main_file.c calls h5out_configure(test.hdf5_output) once at start-up, with
 *  <hdf5_output> from the XML input (or "hdf5_output" from the JSON one). A 1
 *  there enables this output outright. A 0 -- or an input carrying no such
 *  field, which parses as 0 -- hands the decision on to HPCOPT_HDF5=1, which
 *  is also what h5out_enabled falls back to should h5out_configure never be
 *  called at all. The environment still works; it is simply no longer the only
 *  way in. This comment used to say "enabled ONLY when the environment
 *  variable HPCOPT_HDF5 is set to 1", which stopped being true when the input
 *  field was added, and sent readers hunting for an env var to explain a file
 *  the input had asked for.
 *  When disabled, every entry point below is a cheap no-op, so the classic
 *  CSV / log output is completely untouched.
 *
 *  Per MPI process (master + each worker) a file  part_id<idp>.h5  is written
 *  incrementally into the current run directory. It contains:
 *     root attrs : idp, is_master, benchmark_type, dim, VTR, VTR_default,
 *                  max_eval, maxtime, n_run
 *     /convergence/time    (extensible 1D f64)  -- only rows where best improved
 *     /convergence/fx      (extensible 1D f64)
 *     /convergence/n_eval  (extensible 1D i64)
 *     /best/fx     (scalar f64)   best objective value found by this process
 *     /best/time   (scalar f64)   wall time (s) at which it was collected
 *     /best/n_eval (scalar i64)   evaluation count at that moment
 *     /best/x      (1D f64[dim])  decision variables of the best solution
 *     /anytime/time    (1D f64)   the anytime record (src/output/anytime.c):
 *     /anytime/n_eval  (1D i64)   every new best of this process at the moment
 *     /anytime/fx      (1D f64)   it was evaluated, on the method's clock; one
 *                                 length, possibly 0; absent on a problem with
 *                                 nonlinear constraints (results.json: null)
 *
 *  The file is flushed after every append so a crash still leaves valid data.
 *
 *  When a run finishes properly the master calls h5out_merge(), which copies
 *  every  part_id*.h5  into a single  results.h5  (one group /worker_<idp> per
 *  process) and removes the individual part files, to respect file quotas.
 *  results.h5 additionally carries the two run-wide blocks that no part can
 *  hold, the same two results.json carries (see output_json.h):
 *     root attrs : format, benchmark_type, dim, VTR, VTR_default, max_eval,
 *                  maxtime, n_run, seed, method, local_solver, input_file,
 *                  output_dir, nproc, log_scale, translation, num_workers
 *     /global/   : fx, x, n_eval, time, time_vtr, iterations, totaltime,
 *                  fail_evals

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
 * ============================================================================
 */

#include <structure_paralleltestbed.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Enable/disable HDF5 output explicitly (from the XML <hdf5_output> field).
 * Call once, early, before any other h5out_* call. Overrides the env-var
 * fallback below.
 */
void h5out_configure(int on);

/*
 * Returns 1 if HDF5 output is enabled. Source of truth: h5out_configure() if it
 * was called; otherwise falls back to the env var HPCOPT_HDF5=1 (cached).
 */
int  h5out_enabled(void);

/*
 * Returns 1 if HDF5 output was ASKED for. Differs from h5out_enabled()
 * after a write failure: h5out_enabled() goes to 0 and this does not.
 * h5out_merge runs on this predicate, so anything judging whether the
 * merge was complete must ask this and not h5out_enabled().
 */
int  h5out_requested(void);

/*
 * Set the directory where this process must write its part_id<idp>.h5.
 * Called once per run (by every rank, with the identical run directory) so
 * master and workers agree on the location regardless of how the legacy code
 * later mutates test.output_graph. If never called, the directory is derived
 * from test.output_graph as a fallback.
 */
void h5out_set_rundir(const char *dir);

/*
 * Fortran-callable hook (name-mangled -> savehdf5point_).
 * Records one convergence point for the calling process. The C side keeps the
 * running best and only appends a row when *fx strictly improves it. The .h5
 * file is created lazily on the first improving call.
 *
 *   exp1_   : experiment_total*  (opaque)
 *   fx      : current best objective value
 *   x       : decision vector (length *nvar)
 *   nvar    : problem dimension
 *   n_eval  : cumulative function evaluations
 *   t       : wall-clock time in seconds since the run started
 */
void savehdf5point_(void *exp1_, double *fx, double *x, int *nvar,
                    long *n_eval, double *t);

/* Close the current process file, writing the /best group. Safe if no file
 * was ever opened (process logged no improvement). Called once per run. */
void h5out_end(void *exp1_);

/*
 * Master-only: merge part_id0.h5 .. part_id<nproc-1>.h5 from rundir into
 * rundir/results.h5, write the `run` root attributes and the /global group
 * listed above, then unlink the parts that went in.
 *
 *   * a part that is not there is skipped, not waited for;
 *   * results.h5 is NOT created when nothing could be merged -- an empty
 *     merged file that looks like a result is worse than no file;
 *   * exactly the parts that went in are unlinked;
 *   * `global` is read from the result struct as updateresultsess_ left it,
 *     so this must be called after the solver has returned;
 *   * DBL_MAX (no evaluable point, VTR never reached) is written AS THE RAW
 *     DOUBLE -- /global/fx and /global/time_vtr are f64 datasets and HDF5 can
 *     spell it. results.json writes null there instead, because JSON
 *     cannot. It is ONE of the documented divergences; the list at the
 *     top of this header is the authoritative one.
 *
 * Returns the NUMBER OF PARTS MERGED, 0 when nothing was written. It used to
 * return 0 for success and non-zero for an error: every caller has to be read
 * with that in mind.
 */
int  h5out_merge(const char *rundir, int nproc, const result_solver *global,
                 const experiment_total *exp);

/* h5out_drop_detail_files HAS MOVED and been renamed: it is
   output_drop_detail_files, declared in output_files.h. It was never about
   this format -- it removes the CSVs once EITHER results.h5 or results.json
   holds them -- and keeping it here put a decision keyed on results.json
   inside the one translation unit that is compiled against the embedded HDF5
   1.8.12 headers. */

#ifdef __cplusplus
}
#endif

#endif /* OUTPUT_HDF5_H */
