# Output formats

A run writes its results in up to three shapes, and which ones it writes is
decided by three independent switches inside `<run>`:

```xml
<run>
    <detail_output> 1 </detail_output>   <!-- the CSVs, the .m plot scripts, logfile_id<N> -->
    <hdf5_output>   1 </hdf5_output>     <!-- one results.h5   for the whole run -->
    <json_output>   1 </json_output>     <!-- one results.json for the whole run -->
    <logfile>       0 </logfile>         <!-- optional: no per-rank logfile_id<N>; absent means 1 -->
</run>
```

`<output>` is still accepted as the old name for `<detail_output>`, so every
existing input keeps working; `<detail_output>` wins when both appear. All three
default to 0, and `HPCOPT_HDF5=1` / `HPCOPT_JSON=1` in the environment are the
fallback when the input asks for neither (`src/input_module/input_module.c:509-`,
`h5out_configure` / `jsonout_configure`).

**`<logfile> 0 </logfile>` (inside `<run>`, absent means 1) drops the per-rank `logfile_id<N>` and nothing else.** The logfile is by far the largest output (every rank appends to it several times per iteration, population dump included, and the merged files embed it as `/worker_N/log`): a 3-hour 6-rank COSHADE run on AMIGO B4 wrote 520 MB of logfiles and a 525 MB `results.h5` holding 1 MB of data. With `<logfile> 0`, the convergence curves, the best point, the CSVs and the COSHADE telemetry are still written. Use it for long campaigns. JSON inputs spell it `"logfile": 0`.

**The CSVs are written whenever ANY of the three is on.** The merged formats are
built by embedding those files, so they have to exist while the run is going;
with `<detail_output> 0` they are deleted at the end, once a merged file
demonstrably holds them (see [The drop rule](#the-drop-rule)). That is the only
reason a "JSON only" run still touches the disk per rank.

`results.json` and `results.h5` **carry the same information**. That is not a
claim about the writers, it is checked: `validation/compare_json_h5.py` walks
both files field by field, in both directions, and suite block 1x runs it over
every run directory of a 3-rank sweep. The handful of places where the two
formats spell the same fact differently are listed in
[Documented divergences](#documented-divergences) and are the only exceptions
the comparator accepts.

---

## 0. What a run writes

The file set, by method. This is the behaviour `validation/manifest/rules.py`
encodes and block 1om holds nine real runs to on every gate.

| method | ranks writing `convergence_id<N>.csv` | convergence plot | other plots |
|---|---|---|---|
| CeSS | every rank, rank 0 too | `convergence_id1.m` (rank 1 gathers the curves) | `gantt.m`, `percentage_id0.m` |
| saCeSS | 1 .. N-1 (the master writes none) | `convergence_id1.m` | `gantt.m`, `percentage_id0.m` |
| aCeSS_dist, eSSm | every rank | `convergence_id0.m` | `gantt.m` |
| hyper, saCDE, coshade | 1 .. N-1 | `<rundir>.m`, **next to** the run directory | `gantt.m` |
| ScatterSearch, shade (sequential build) | 0 | `convergence_id0.m` | none |

Every MPI rank also writes `gantt_id<N>.csv`, `hyper_gantt_id<N>.csv` and
`logfile_id<N>`; rank 0 writes `percentage_id0.csv`. With `<detail_output> 0`
they are deleted once a merged file holds them ([The drop rule](#4-the-drop-rule));
`<logfile> 0` leaves the logfiles out.

Every rank that evaluates the objective -- all of them, except the masters of
saCeSS, hyper and saCDE -- also writes `anytime_id<N>.csv`, the flushed copy of
its [anytime record](#the-anytime-record), whenever the run writes files at all
and whatever `<verbose>` says; it goes with the detail files under the drop rule.

Known quirks. All of them are older than this document and are kept as they
are; they are listed so that nobody mistakes them for a new defect. The
candidate fixes named below are reported, not applied:

* **The master methods' plot lives next to the run directory.** hyper, saCDE
  and coshade name their convergence plot after rank 0's output path, which
  for a master is the run directory itself: the plot is `<rundir>.m` beside
  it, and `<detail_output> 0` does not remove it.
* **That plot is not a runnable MATLAB function.** `plot()` starts the file
  with rank 0's entry, the run directory. Since 286ba05 that entry is skipped
  before anything is written, so the file holds the curves of ranks 1 .. N-1
  but neither the `convergence()` header nor the `prev_interpol` helper it
  calls. In May 2026 the same entry ended the run with `exit(1)`
  (`next_line: Is a directory`) after writing only the header (delta D32). A
  candidate fix is to write the header at the first entry that is a file.
* **The sequential methods write the detail files only with `<verbose> 1`.**
  Their `initprintfile` call is guarded by `iterprint`; at `<verbose> 0` a
  sequential run leaves only the merged files, if any.
* **Sequential shade leaves `gantt_id0.csv`, `hyper_gantt_id0.csv` and
  `percentage_id0.csv` empty.** Its `initprintfile` takes the parallel branch,
  which opens them and, without MPI, never writes them.
* **`graphs_message` prints the 2023 plot name.** Its line is
  ` CONVERGENCE GRAPH MATLAB : <rundir>/convergence_id*.csv.m`, while the files
  have been `convergence_id<N>.m` since March 2024 (delta D05). A candidate
  one-line fix.

No row is appended to the convergence CSVs at maxtime (delta D23): they end
at their last improvement, as in 2024, and the run's total time is
`/global/totaltime` of the merged files.

Nothing is written outside the run directory but that `<rundir>.m`, and
nothing relative to the working directory: every path is built from the
output directory given on the command line. The one exception is opt-in:
`LS_AUDIT=<prefix>` writes `<prefix>.rank<N>.csv` wherever the prefix points.
Block 1om runs each method from an empty working directory that must stay
empty.

Every line each of these files can hold is in
`validation/manifest/formats_head.tsv`, generated from `src/output/output.c`;
the lines the methods print themselves are the one table
`validation/manifest/method_lines.py`. [Section 9](#9-against-2024-every-difference-and-why)
has the history.

---

## 1. The detail files (CSV and log)

One set per rank, in the run directory, with the rank in the name.

| file | columns |
|---|---|
| `convergence_id<N>.csv` | `Time,BestFx,N_evals,N_Call_Local_solver,N_Migration` |
| `gantt_id<N>.csv` | `Time,State` |
| `hyper_gantt_id<N>.csv` | `Time,Metaheuristic` |
| `percentage_id<N>.csv` | `Time,BestFx,Percentage` — master only (rank 0) |
| `logfile_id<N>` | free text: the run log of that rank |
| `convergence_id<N>.m`, `percentage_id<N>.m`, `gantt.m` | generated MATLAB plot scripts, derived from the CSVs |
| `anytime_id<N>.csv` | `time,n_eval,fx` — the anytime record of that rank, see below |

Every CSV is a header row of names followed by comma-separated numbers. The
reader both merged formats use is one function, `csv_table_read`
(`src/output/csv_table.c:31`): at most 16 columns, an empty header name becomes
`col`, and a field a row does not have is filled with `0.0`. One reader is the
point — with two, the two formats would agree by luck.

`convergence_id<N>.csv` stops at the row that meets the VTR (`output_stop` in
`printiteration_`, `src/output/output.c:1229-`). The in-memory curve does not:
`savehdf5point_` has no such latch, so on a run that reaches its target the
`convergence` block of the merged files keeps growing after the embedded
`csv.convergence` has stopped. Both merged formats do the same thing, so they
still agree with each other; the CSV and the curve inside the same file do not.
This is deliberate and recorded in internal note 2026-09-14-phase5-gate.

A time-bounded run gets no extra row at maxtime. From 2026-07-17 (8f65fbc)
every rank >= 1 appended one -- Time = maxtime, BestFx and N_evals repeated --
and the merge embedded it too; 0275fac removed it, back to the 2024 curves
(delta D23).

**The fides lines on stdout.** Besides `Call to local solver` / `Stop local
solver` (with `<iterprint>` 1), each fides-family search prints one line of its
own on stdout (a plain `printf`), whatever `<iterprint>` says:

    fides gn=<0|1> exit=<code> (<name>) fval=<%.10e> niter=<n> local_evals=<n>[ budget_exhausted=1][ raw=<code>][ refused=<n>]
    fidesc gn=<0|1> exit=<code> (<name>) fval=<%.10e> niter=<n> local_evals=<n>[ budget_exhausted=1][ status=<status>]

The first is `callfides_` (`fides`, `fides.gn`: fides-cpp), the second
`callfidesc_` (`fidesc`, `fidesc.gn`: fidesc). `gn` is 1 for the Gauss-Newton
Hessian (`.gn`), 0 for BFGS. `fval` is the best value the search found, in the
search's evaluation mode (||R||^2 on AMIGO); DBL_MAX when no search ran.
`local_evals` is the evaluations it made.
fidesc's `exit`, in order of precedence:
- -7 (always with `budget_exhausted=1`): the budget ended the search: the global
  time/evaluation guard refused an evaluation, no time was left before it could start
  (nothing evaluated), or it reached its own `<evalmax>` cap;
- -6: no finite point was found;
- otherwise fidesc's own exit flag: 1, 2, 3 converged on ftol, xtol, gtol; -1 iteration cap;
  -2 time; -3 not finite; -4 a start or a trial point outside the box (exceeded_boundary; possible with niter>0); -5 trust region too small;
- -100 (`<name>` is `exception`): an internal error of fidesc, whose status name
  (`fides_status_name`, for example `ValueError`) follows in ` status=<status>`.

A pattern `fides gn=` does not match a fidesc line, so a collector that reads
both matches `fidesc? gn=`.

### The anytime record

The convergence curve is written by the methods at the end of an iteration or a
generation, and that is too coarse to say what a run had found **by its
`<maxtime>`**: on AMIGO B1 one eSS iteration or one eLSHADE+ generation lasts
longer than a 3-hour budget, so the curve has a point near the start and one past
the limit, and runs overshoot the limit (inside a local solver, for instance).
The anytime record is made from the evaluation hooks instead
(`src/output/anytime.c`; internal note 2026-10-20-anytime-trace-design):
one row per **strict improvement of the best cost the rank has evaluated**, made
at the moment the objective returns it.

* `time` — seconds since the run started, on the clock and from the origin the
  method compares with `<maxtime>`: `MPI_Wtime() - initTIME` for the MPI methods
  (their `starttime`, which `saveinittime_` stores), and `CLOCK_MONOTONIC` from the
  instant ScatterSearch and shade start their `SYSTEM_CLOCK` -- the clock their
  8-byte `SYSTEM_CLOCK` reads, in nanoseconds, so the record and their `cputime1`
  are one clock. `time <= maxtime` therefore means "found within the budget, on
  the clock the run stops on". (Until 2026-10-21 the two methods read
  `SYSTEM_CLOCK` into default integers: milliseconds folded at 2^31, a wrap every
  24.86 days of the node's uptime, and a `cputime1` that went negative on a run
  that straddled one; the record's clock never wrapped.) **In an MPI build** the
  two sequential methods still time themselves with `SYSTEM_CLOCK` while the
  record reads `MPI_Wtime`: one clock only where `MPI_Wtime` is `CLOCK_MONOTONIC`,
  so a campaign that credits runs by `<maxtime>` runs them from the sequential
  build.
* `n_eval` — this rank's evaluation counter at that moment, counted the way the
  method counts what it adds to `/global/n_eval` (the sum over the ranks at the
  end): evaluations the run-time guard refused are not counted; NL2SOL's size
  probe is counted when NL2SOL then runs; a fides callback the guard refused is
  not (until 2026-10-21 it was, fides counting its callbacks). One deviation: the method does not count the
  re-evaluation that ends its final refinement (`finalize_algorithm`), the record
  does, so a rank's final count can exceed its share of `/global/n_eval` by one.
* `fx` — the cost the objective returned, the raw double.

Only **cost-mode evaluations make rows**, the mode of the global phase. In the
other modes the value is not the cost the method credits -- AMIGO returns
`||R||^2` summed from the residuals when residuals or a gradient are asked for,
and 0 with the Jacobian alone -- so NL2SOL and NLopt LBFGS/VAR1 evaluations, and
fides' and fidesc's derivative evaluations, are counted and make no row; every local search ends
with the method re-evaluating the solver's result in cost mode, and that evaluation
records what the search found. dhc, misqp, NLopt SBPLX/BOBYQA/PRAXIS and CMA-ES are
recorded at the moment each point is evaluated, and so is the cost alone that fides
asks for at each trial point (site 7, in the global phase's mode, since 2026-10-21), and the one fidesc evaluates
first at each trial point (site 10, `ANYTIME_SITE_FIDESC`). A failed or non-finite cost (NaN, `+-inf`,
`+-DBL_MAX`) is never a row. **On a problem with nonlinear constraints the record
is off** (the method's best there is a penalised cost the C side cannot
reproduce): no rows, no file, no `/anytime` group, `"anytime": null`.

The record is the best over the evaluations, not the method's incumbent. The
two agree at the end of a run except where the method discards a point it
evaluated -- a local search whose result's re-evaluation the run-time guard
refused never reaches the incumbent, although the solver evaluated it -- and then
the record's last `fx` is the lower one.

**What a run is credited with** is the best cost its record holds at
`time <= maxtime` (`best_by`, section 6): cost evaluations, made by the limit, and
nothing else. A local search that works in another mode -- NL2SOL on residuals and
their Jacobian, NLopt LBFGS/VAR1 and fides with gradients -- improves the record
when the method re-evaluates its result in cost mode, so that progress counts from
the instant of the re-evaluation, and only if it is made before `<maxtime>`. The
run-time guard makes that re-evaluation -- and the final refinement's -- even inside
its reserve when its estimate of one evaluation says it ends by `<maxtime>` (since
2026-10-21: before, a search that ran into the end of the run had its result refused
there and lost, from `/global` and, for NL2SOL, from the record); when it does not
fit, the search is not credited (the record keeps what the cost evaluations had
found). The guard can let a few
evaluations through after `<maxtime>` -- its checkpoint stride, an evaluation in
flight -- and they are in the record without being credited.

The text file `anytime_id<N>.csv` is created at the rank's first row: the header
`time,n_eval,fx`, then one line `%.17g,%ld,%.17g` per row, each written and
flushed when the row is made. A run killed by SLURM (or `timeout -s KILL`) before
its merge therefore leaves every row it had made. It is written when the run
writes files at all (any of `<detail_output>`, `<hdf5_output>`, `<json_output>`),
whatever `<verbose>` says, and is a detail file: kept with `<detail_output> 1`,
removed with the CSVs by the drop rule once the merged files hold every rank's
whole record -- when a row could reach only the text file (the arrays could not
grow) or a rank's `/anytime` could not be written, the text files stay and stderr
says so (section 4). A run that writes files starts by removing this rank's
`anytime_id<N>.csv` and `anytime_all_id<N>.csv` left in its directory by an
earlier run, so a rerun that ends before its first row leaves no stale rows. The
rows are also `/worker_N/anytime` (section 2) and `workers[k].anytime`
(section 3).

`HPCOPT_ANYTIME_ALL=1` (diagnostic, read at the start of each run) also writes
every counted evaluation to `anytime_all_id<N>.csv`
(`time,n_eval,fx,recordable,site`); the drop rule leaves that file alone.

---

## 2. `results.h5`

One file per run directory, written by rank 0 after the solver returns, by
merging one `part_id<N>.h5` per rank and then unlinking exactly the parts that
went in (`h5out_merge`, `src/output/output_hdf5.c`). A part that is not there is
skipped, not waited for, and the file is not created at all when nothing could
be merged — an empty merged file that looks like a result is worse than no file.

### Root

| name | kind | type |
|---|---|---|
| `format` | attribute | string, currently `hpcopt-results/1` |
| `num_workers` | attribute | i32 — the number of parts MERGED |
| `benchmark_type` | attribute | string |
| `dim`, `n_run`, `nproc`, `log_scale`, `log_search`, `translation` | attributes | i32 |
| `seed` | attribute | i64 |
| `VTR`, `VTR_default`, `max_eval`, `maxtime` | attributes | f64 |
| `method`, `local_solver`, `local_solvers`, `input_file`, `output_dir` | attributes | string |
| `shade_np0` | attribute, **only** on a shade run whose initial population came from `HPCOPT_SHADE_NP0` (experimental) | i32 — that population |
| `global` | group | see below |
| `worker_<idp>` | group, one per merged rank | see below |

The root attribute set **is** the `run` block of the JSON, name for name. The
seven that also appear on each worker group (`benchmark_type`, `dim`, `VTR`,
`VTR_default`, `max_eval`, `maxtime`, `n_run`) are repeated at the root on
purpose, so that one question has one answer in one place in both formats.

An added key does not change the format id: `results.h5` and `results.json`
stay `hpcopt-results/1` when a field is added (as `local_solvers` was, delta
D31, the `anytime` record D33, `shade_np0` D34 and `log_search` D35), so a reader
must ignore keys it does not know. A
key that is renamed, removed or changes meaning needs a new id.

`shade_np0` (experimental) is the initial population a `shade` run took from the
environment variable `HPCOPT_SHADE_NP0` instead of its `18*nvar` rule; it is there
only then, so a run with the variable unset carries exactly the attribute set
above (and results.json's `run` block the same keys). `NP0 = <n> (HPCOPT_SHADE_NP0)`
is printed on stdout and written to `logfile_id0` in the same case. An invalid
value never gets this far: the setup refuses it with ERROR[68].

`local_solvers` is the roulette pair of `<local_solvers>` as the parser stores
it (`"a,b"`, e.g. `"dhc,nlopt.SBPLX"`): the two solvers the local search of a
shade or coshade run draws between when `<solver>` is empty. It is `""` for a
run with a fixed `<solver>`, which `local_solver` names. COSHADE's `/settings`
rows give the two arms by their position in this pair.

`log_scale` is the input's `<log_scale>`: 1 when new points are generated
log-uniformly, MEIGO's `log_var` semantics. It changes how new points are drawn
and nothing else: the generators draw each variable in `[log lb, log ub]`
(`[log eps, log ub]` when `lb` is 0) and map the draw back, and a variable whose
log box is empty, inverted or not finite is drawn linearly (rank 0 says so on
stderr). The search itself is in the problem's natural coordinates, and so is
every point either file holds.
`log_search` is the input's `<log_search>` (0 when absent): 1 when ScatterSearch
or shade searched the sampling space itself -- each new point kept in the
coordinates it was drawn in, `log(x + s)` for a variable drawn in log, and the
whole method and its local search working there (internal note 2026-10-20-log-search-design). It changes nothing in
the files' coordinates: every `x` of both files -- `/global/x`, every
`/worker_N/best/x` -- is still natural, mapped from the method's point where it
reaches the output (`savehdf5point_`, `updateresultsess_`), and every `fx` is the
cost of that natural point.
`translation` is 1 when at least one variable is shifted for sampling: a variable
drawn in log scale whose `lb` is negative is drawn in the log box of
`[lb + s, ub + s]`, `s = 1 - lb`, and moved back by `s`
(`hpcopt_sampling_any_shift`, `include/method_module/sampling_space.h`). No point
is ever stored shifted. Until the natural-coordinates change (b16c038)
`translation` was 1 whenever `<log_scale>` met a negative bound, and then the
search itself ran in shifted coordinates: the sequential methods wrote their `x`
shifted (D06).

### `/global` — the run, reduced

Eight datasets, all scalars except `x`, read from the `result_solver` struct as
`updateresultsess_` left it:

```
/global/fx           f64   the best cost of the run
/global/x            f64[dim]   the vector that achieved it -- written ONLY when
                                bestx_value != NULL && dim > 0
/global/n_eval       i64   the run's evaluations, summed over the ranks
/global/time         f64
/global/time_vtr     f64   DBL_MAX when the target was never reached
/global/iterations   f64
/global/totaltime    f64
/global/fail_evals   i64
```

**`/global/n_eval` and `<maxevaluation>`.** For **saCeSS and COSHADE**
`<maxevaluation>` is the total number of objective evaluations of the run over
all ranks -- the number `/global/n_eval` and stdout's `TOTAL EVALUATIONS` report
(since 2026-11-18). Each worker stops when its view of that total -- its own count
plus the counts the other workers send it (MPI tag 919) -- reaches it. Since
2026-11-19 the budget holds inside an iteration too (D41): once its initial
population is in, a worker admits an evaluation only while its view is below the
budget, and it exchanges counts in the evaluation path as the budget left
shrinks -- every `(E - view) / (4 W)` of its own evaluations, and whenever the
run has had time to spend a quarter of what was left; a run bounded by time does
neither -- besides at the stop test, once per iteration, and before each local
search. The stop is still tested between iterations: the first worker whose view
reaches the budget trips it, and the others stop on its signal. So a run ends
above the budget only by the initial population, when it alone exceeds the
budget (it is never cut); what the workers evaluated before they learned that
the budget was spent; the local searches already started, each capped to its
worker's share when it started and unseen by the other workers until it ends;
and the final refinement of each worker that trips the stop (one, rarely two at
once), which keeps its whole `<evalmax>` (COSHADE: the profile's
`local_max_evals`, up to 100 times the dimension) and is
not capped by the budget. Each local search gets at most its worker's share of
what is left, `ceil((E - view) / W)`: its `<evalmax>` (COSHADE:
`local_max_evals`) becomes the share whenever the share is smaller, which is
not only near the end -- with `<evalmax>` 10000 (the campaign templates) and E
2e4 on 4 ranks the share is below it from the first search. A search is skipped
when the share is below the fewest evaluations its solver runs with (200 for
nl2sol.dn2gb, `3*(p+2)` for nl2sol.dn2fb, `3*(ncont+1)` for misqp; on a budget
per worker that small, from the first search), and a search configured uncapped
(`<evalmax>` 0, how NLopt and misqp are told to run uncapped) is not capped by
the share. On a budget that is small against the final refinement it is most of
the run: block 1cc's COSHADE input (dimension 10, `NP0` 180) with
`<maxevaluation>` 100 on 3 ranks reports 1180 in every run, the initial
population and rank 1's refinement of 1000 (640 to 1640 before 2026-11-19, as
which workers tripped varied; 147-247 on master f5f2961). For these two the
budget guard never latches on evaluations: an evaluation the bound refuses is
skipped as one the time guard refuses -- not made, not counted in n_eval -- and
stdout's `EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations)` keeps
its wording and counts the refusals of both. For **CeSS,
aCeSS_dist, eSSm, hyper and saCDE** nothing changed: each rank stops, and the
guard refuses, when its own count times the number of ranks that evaluate
reaches `<maxevaluation>`, a per-rank extrapolation that does not bound
`/global/n_eval`. For the **sequential** ScatterSearch and shade it is the run's
own count.

### `/worker_<idp>` — one rank

```
@idp                 i32
@is_master           i32
@benchmark_type @dim @VTR @VTR_default @max_eval @maxtime @n_run
                           the per-rank echo of the run block

/convergence/time    f64[n]     the improvement curve of this rank
/convergence/fx      f64[n]
/convergence/n_eval  i64[n]     -1 on a rank that evaluates nothing (the master)

/best/fx             f64        only when the rank recorded an improvement
/best/time           f64
/best/n_eval         i64
/best/x              f64[dim]   only when that improvement carried a vector

/anytime/time        f64[m]     the anytime record of this rank (section 1):
/anytime/n_eval      i64[m]     every new best at the moment it was evaluated,
/anytime/fx          f64[m]     on the method's clock; m may be 0 (a master
                                that evaluates nothing); the group is absent
                                only when the record is off (nonlinear
                                constraints)

/settings/rows       f64[n,15]  COSHADE only: one row per configuration this
                                rank ran, the first from the initial draw and
                                one more for every adaptation it adopted
/settings@columns    string     "iter,time,branch,balance,n2,n1,
                                local_max_evals,bound_rule,solver_a,solver_b,
                                profile,config_id,accept,r0,r1", the names of
                                the 15 columns, comma separated

/reception/lineage   i32        COSHADE only: how the points the master
/reception/worst     i32        forwarded to this rank entered its population
/reception/discard   i32        (by lineage, over the worst, discarded)
/reception/sent      i32        and how many solutions it offered the master
                                over the whole run

/csv/<file>/<column> f64[rows]  <file> in {convergence, gantt, hyper_gantt,
                                percentage}, one dataset per column, the CSVs
                                of section 1 embedded verbatim. A group exists
                                only when that CSV was there.
/log                 string     logfile_id<N>, the whole text, one scalar
                                variable-length dataset
```

A group is created only when there is something to put in it. No `/best` for a
rank that never improved (the master of a saCeSS run is the standing case), no
`/csv/convergence` where that rank wrote none, no `/log` when the logfile could
not be read.

`/settings` and `/reception` follow the same rule, and follow it strictly: they
hold what a method chose to record about its own configuration, only COSHADE
records anything, and a saCeSS run therefore produces exactly the file it
produced before the two groups existed. `/settings` appears on the master too
(it draws a configuration like everybody else); `/reception` does not (the
master receives nothing).

**What the `reception` counters count exactly.** `lineage + worst + discard` is
exact *per message this rank received*: it counts the forwards the worker took a
decision on — no forward is counted twice and none is missed. `sent` counts the
solutions this worker *offered* the master. Each one was handed to MPI except
an offer made once a stop is known on that rank while its previous message is
still unmatched (in practice only a message above the eager limit, i.e. B1,
stays unmatched that long): `sendbestsolutionslave_` skips it rather than wait
for a master that may have left its loop, and it is counted all the same (the
logfile shows its "slave final send" line too). The rank's `[hpcopt] teardown`
line on stderr gives the number of offers skipped. `lineage + worst + discard`
is not, however, the count of forwards the master *sent*:
`returnwindowvalueslave_` (`parallel_functions_cooperative_eSS.c:449`) drains
the tag-150 slot in a loop
and keeps only the last message, so a burst that arrives while a worker is
inside a local solve reaches the lineage rule as a single candidate and the rest
are never seen. A worker's totals may therefore be lower than the master's
`forwarded`. The master's own `rejected` is per *sweep*, not per message: it
counts the sweeps whose best candidate beat neither the best known point nor
`vtr`.

The columns of `/settings/rows`, in order:

| column            | meaning                                                  |
|-------------------|----------------------------------------------------------|
| `iter`            | the iteration the row was recorded at (0 at the draw)      |
| `time`            | seconds since the start of the run                         |
| `branch`          | 0 for the initial draw, otherwise the adaptation action the master chose: 1 copy, 2 fresh, 3 random, 5 second request |
| `balance`         | the global/local balance of the configuration              |
| `n2`, `n1`        | the local-search counters                                  |
| `local_max_evals` | the evaluation cap of one local search                     |
| `bound_rule`      | 1 clip, 2 reflect, 3 random reinitialisation, 4 wrap, 5 midpoint |
| `solver_a`, `solver_b` | the two roulette arms, as positions in `<local_solvers>`: 1 the first name, 2 the second (`COSHADE_ARM_FIRST`/`COSHADE_ARM_SECOND`, `coshade_profiles.f90`) |
| `profile`         | 1 intensive, 2 balanced, 3 diverse                         |
| `config_id`       | the identity of the configuration                          |
| `accept`          | 1, the settings message's accept slot as it was packed     |
| `r0`, `r1`        | the two reserved slots of the settings message, both 0 in a recorded row: the row is packed locally from the configuration in force, and the action the master sent in slot 11 is what `branch` holds |

Positions and never names: the names are the input's `<local_solvers>`, which the
root attribute `local_solvers` records (`"a,b"`), and a copy of them in every
row would be a copy that can drift. Until 2026-12-05 this table gave fixed solver
ids (1 `nl2sol.dn2gb`, 2 `fides`, ...), which no code has written since the
roulette pair came from the input.

---

## 3. `results.json`

The same run, in text, written by the same merge shape (`jsonout_merge`,
`src/output/output_json.c`). The per-rank `part_id<N>.json` files are spliced in
**verbatim** — they are valid JSON objects this same module wrote, and copying
the bytes is what makes "results.json carries exactly what the parts carry" a
property of the code rather than of a second parser's opinion.

```json
{
  "format": "hpcopt-results/1",
  "run": {
    "benchmark_type": "noiselessBBOB_suite", "dim": 10,
    "VTR": -54.939999989999997, "VTR_default": -54.939999989999997,
    "max_eval": 1000000.0, "maxtime": 1.0, "n_run": 1, "seed": 0,
    "method": "saCeSS", "local_solver": "dhc", "local_solvers": "", "log_search": 0,
    "input_file": "inputs/bbob_validate.xml", "output_dir": "out",
    "nproc": 3, "log_scale": 1, "translation": 1
  },
  "global": {
    "fx": 90.342647518613092, "x": [-2.9274275482628571, "..."],
    "n_eval": 81156, "time": 1.0024745420000016,
    "time_vtr": null, "iterations": 210.0,
    "totaltime": 1.0024745420000016, "fail_evals": 0
  },
  "num_workers": 3,
  "workers": [
    {
      "idp": 0,
      "is_master": 1,
      "run": { "benchmark_type": "...", "dim": 10, "...": "..." },
      "convergence": {"time": [], "fx": [], "n_eval": []},
      "best": {"fx": null, "time": null, "n_eval": null, "x": null},
      "anytime": {"time": [], "n_eval": [], "fx": []},
      "settings": {"columns": ["iter", "time", "branch", "..."],
                   "rows": [[0.0, 0.031, 0.0, 0.07, 3.0, "..."]]},
      "reception": {"lineage": 4, "worst": 1, "discard": 0, "sent": 2},
      "csv": {
        "convergence": {},
        "gantt": {"Time": [0.005006831, 0.056485244], "State": [1, 1]},
        "hyper_gantt": {"Time": [], "Metaheuristic": []},
        "percentage": {"Time": [], "BestFx": [], "Percentage": []}
      },
      "log": "\nID[0] - MASTER : ..."
    }
  ]
}
```

Layout notes, all of them deliberate:

* `idp` and `is_master` are top level in a worker; the rest of the HDF5 worker
  attributes are its `run` object.
* **Every key is always present.** A consumer never has to ask whether a key
  exists: there is `null` or `{}` where the HDF5 has no group at all. A rank
  that never improved still gets an entry.
* **`settings` and `reception` are the one exception**, for the reason the
  HDF5 side gives above: they are there exactly when `/settings` and
  `/reception` are, so that the files of a method that records no telemetry
  are untouched. `columns` is the list of the 15 names the HDF5 carries as one
  comma-separated attribute, and `rows` is a list of 15-number lists holding
  the same numbers in the same order as the 2-D dataset.
* `anytime` is the rank's anytime record, the three arrays of `/anytime` in the
  same order; `null` exactly when the record is off (nonlinear constraints),
  where the HDF5 has no group.
* `num_workers` is the number of parts **present** on disk. The HDF5 writes the
  number **merged**. They are equal unless a part exists and cannot be opened —
  see the divergences.
* **Numbers.** Doubles are rendered with `%.17g`, and a `.0` is appended when
  the rendering has no `.`, `e` or `E`, so a measured `10.0` stays a double
  instead of reading back as an integer. Integers are printed as integers:
  `idp`, `is_master`, `dim`, `n_run`, `n_eval`, and the five counting CSV
  columns `N_evals`, `N_Call_Local_solver`, `N_Migration`, `State`,
  `Metaheuristic`. This makes the JSON MORE typed than the HDF5, where every
  CSV column is a double because that is what `csv_table_read` produced.
* **`null`.** `DBL_MAX`, `-DBL_MAX`, `+-inf` and NaN all become `null` — JSON
  has no spelling for any of them. `"time_vtr": null` is how "the target was
  never reached" reads.
* **Strings.** `"`, `\`, `\b \f \n \r \t` and other bytes below `0x20` are
  escaped (the last as `\u00xx`); bytes `>= 0x80` pass through untouched, so a
  UTF-8 logfile stays UTF-8.
* A part that could not be fully written is removed rather than left truncated:
  a short JSON file parses as far as it goes and then lies about the run.

---

## 4. The drop rule

With `<detail_output> 0`, the CSVs, their `.m` companions, `logfile_id<N>` and
`anytime_id<N>.csv` are deleted at the end of the run — but only on this condition
(`merge_and_drop_outputs`, `src/main_file.c:60-`):

> **every format that was REQUESTED merged every rank: `merged == nproc`.**

`anytime_id<N>.csv` has one more condition: every rank's anytime record is whole
in the merged files (`hpcopt_anytime_complete`, reduced over the ranks by
`anytime_record_whole` in `src/main_file.c`). Otherwise those text files are kept,
as the only copy of the rows the merged files lack, and stderr says
`[WARN] <rundir>: the anytime record is not whole in the merged files; anytime_id<N>.csv kept`.

A format that was not requested is not consulted, so a `<json_output> 1`
`<hdf5_output> 0` run still drops on a complete JSON merge. A merge that took
ranks 0 and 1 and skipped rank 2 does **not** license the drop: it used to, and
it deleted the only copy of rank 2's data. A partial merge keeps everything and
says on stderr which ranks are missing and why:

```
[WARN] <rundir>/results.h5: merged 1 of 3 ranks; the detail files are kept,
       missing: rank 1 (part kept, not merged), rank 2 (no part written)
```

Both merges return the number of parts they folded in, and both abandon the
whole merge — removing the half-written file, unlinking no part, returning 0 —
on any splice, write or close failure. That is what makes `merged == nproc` a
completeness test and not a headcount.

The drop never removes `results.h5`, `results.json` or anything it does not
recognise: names are matched exactly against the set this run generates, for the
ranks of this run.

---

## 5. Documented divergences

Four places where the two files say the same thing differently. Each is a
decision in the source, each is checked by `validation/compare_json_h5.py`
rather than assumed, and each is counted on its own `documented divergence` line
so that a real difference cannot be quietly reclassified as one of them. The
list is closed: **anything else that differs is a defect.**

1. **`DBL_MAX` / `+-inf` / NaN.** `/global/fx` and `/global/time_vtr` are f64
   datasets and HDF5 can spell `DBL_MAX`, so it stores the raw double and a
   reader tests it the way `printresults_end` does. JSON says `null`.
2. **An absent string.** `j_str_or_null` writes `null`; `write_str_attr` maps a
   NULL pointer to `""`, because an HDF5 string attribute has no null. So `null`
   opposite `""` is the same fact — for a string and only for a string.
3. **`/global/x`.** The HDF5 writes it only when `bestx_value != NULL && dim > 0`;
   the JSON always emits the key and puts `null` in it.
4. **`num_workers`.** `npresent` (parts on disk) in the JSON, `merged` (parts
   successfully copied) in the HDF5. Equal on every run where every part opens.
   This one is **not** waved through: when the two differ the files make
   different claims about the run, and the comparator reports a mismatch naming
   both counts.

Separately, five ABSENT-vs-EMPTY pairs are one fact spelled twice rather than a
divergence, and the comparator counts them on an `equivalences` line:
`/worker_N/best`, `/worker_N/best/x`, `/worker_N/csv/<file>`, `/worker_N/log` and
`/worker_N/anytime` (the record off: nonlinear constraints) are absent in the HDF5
where the JSON writes `null` or `{}`. A *disagreement* is not: an HDF5 `/best`
next to a JSON `"best": {"fx": null, ...}` is a mismatch, and so are anytime rows
on one side only. A rank that evaluated nothing has an EMPTY record on both
sides, three arrays of length 0, compared as arrays.

`settings` and `reception` are absent in BOTH formats rather than in one, which
is why they are not a fifth pair: they exist only on a run that recorded
telemetry, a saCeSS pair has neither, and there is then nothing to compare
(one format having them and the other not is a mismatch). Their two shapes differ on
purpose and the comparator holds them to each other anyway: the 2-D
`(n, 15)` `rows` dataset against the JSON's list of 15-number lists, compared
flat; the one comma-separated `columns` attribute against the JSON's list of
the same names, compared joined.

And one place where they deliberately AGREE where they could have diverged:
`convergence.n_eval` is **`-1`** in both formats on a rank that evaluates nothing
(the master of every cooperative method). An i64 column cannot hold a null, and a
`null` in the JSON against `-1` in the HDF5 would have created a fifth
divergence for no gain.

---

## 6. Reading the files

### Python

```python
import json

with open("results.json", encoding="utf-8") as fh:
    r = json.load(fh)

print(r["run"]["method"], r["global"]["fx"], r["num_workers"])
if r["global"]["time_vtr"] is None:
    print("the target was never reached")

for w in r["workers"]:
    t  = w["convergence"]["time"]
    fx = w["convergence"]["fx"]
    print("rank", w["idp"], "master" if w["is_master"] else "worker",
          len(t), "improvements")
    # the embedded CSV, column by column
    conv = w["csv"]["convergence"]          # {} when that rank wrote none
    if conv:
        print("   N_evals[0] =", conv["N_evals"][0])
```

```python
import h5py, sys

DBL_MAX = sys.float_info.max

with h5py.File("results.h5", "r") as f:
    print(f.attrs["format"], f.attrs["method"], f.attrs["num_workers"])
    print("fx =", f["/global/fx"][()])
    tv = f["/global/time_vtr"][()]
    print("the target was never reached" if tv >= DBL_MAX else tv)

    # sorted() on the names alone is LEXICOGRAPHIC: worker_10 would come
    # before worker_2. Sort on the rank.
    workers = sorted((k for k in f if k.startswith("worker_")),
                     key=lambda k: int(k.split("_")[1]))
    for name in workers:
        g = f[name]
        print(name, "idp", g.attrs["idp"], "master", g.attrs["is_master"])
        t = g["convergence/time"][:]        # /convergence always exists
        if "best" in g:                     # absent on a rank that never improved
            print("   best", g["best/fx"][()])
        if "csv/convergence" in g:
            print("   N_evals[0]", g["csv/convergence/N_evals"][0])
        if "log" in g:
            print("   log:", len(g["log"][()]), "bytes")
```

The value a run had found **by its `<maxtime>`**, from the anytime record of
every rank (results.json; in results.h5 the same arrays are `/worker_N/anytime`),
or from the text files a killed run left:

```python
import csv, glob, json

def best_by(rows, limit):
    """rows: (time, n_eval, fx), as recorded; the best fx with time <= limit."""
    got = [fx for t, _n, fx in rows if t <= limit]
    return min(got) if got else None

with open("results.json", encoding="utf-8") as fh:
    r = json.load(fh)
T = r["run"]["maxtime"]
rows = [row for w in r["workers"] if w["anytime"]
            for row in zip(w["anytime"]["time"], w["anytime"]["n_eval"], w["anytime"]["fx"])]
print("best by maxtime:", best_by(rows, T))

# a run killed before its merge: the flushed text files (it has no results.json,
# so T is the run's <maxtime> as the input gave it)
rows = []
for p in glob.glob("anytime_id*.csv"):
    with open(p) as fh:
        rows += [(float(a["time"]), int(a["n_eval"]), float(a["fx"])) for a in csv.DictReader(fh)]
print("best by maxtime (text files):", best_by(rows, T))
```

Three h5py habits worth keeping: a string attribute may come back as `bytes`
(`.decode("utf-8")`); a scalar dataset is read with `[()]`, not `[0]`; and the
`worker_<idp>` group names sort **lexicographically**, so `worker_10` lands
before `worker_2` unless the key is the rank — which is what the snippet above
does and why it does it.

### MATLAB

```matlab
r = jsondecode(fileread('results.json'));
fprintf('%s  fx = %.17g  ranks = %d\n', r.run.method, r.global.fx, r.num_workers);
if isempty(r.global.time_vtr)          % JSON null decodes to []
    disp('the target was never reached');
end
% r.workers is a struct array when every worker has the same fields and a cell
% array when they do not -- the master's csv.convergence is {} and a worker's is
% an object, so expect the cell array and handle both:
ws = r.workers; if ~iscell(ws), ws = num2cell(ws); end
for k = 1:numel(ws)
    w = ws{k};
    fprintf('rank %d: %d improvements\n', w.idp, numel(w.convergence.time));
end
```

```matlab
info = h5info('results.h5');
fmt  = h5readatt('results.h5', '/', 'format');
fx   = h5read('results.h5', '/global/fx');
tv   = h5read('results.h5', '/global/time_vtr');
if tv >= realmax
    disp('the target was never reached');
end
t    = h5read('results.h5', '/worker_1/convergence/time');
ev   = h5read('results.h5', '/worker_1/csv/convergence/N_evals');
log  = h5read('results.h5', '/worker_0/log');
```

`realmax` is MATLAB's `DBL_MAX`, which is the test for "never reached" on the
HDF5 side; on the JSON side the same fact is an empty `[]`.

One more MATLAB trap: **`global` is a MATLAB keyword.** `r.global.fx` does parse
as struct-field access from R2016b on — the parser accepts a keyword after a dot
— but it is a spelling that reads as a declaration and that older releases, and
some editors and linters, reject outright. `r.("global").fx` is the safe form,
and so is `g = r.("global"); g.fx`. The JSON key is `global` in both formats and
does not change.

**The snippets in this section have not been executed.** They are written from
the format facts recorded above — the schema, the types and the divergences of
sections 2, 3 and 5 — and the traps they call out are the ones that bite; there
is no MATLAB on the login node and the Python ones are illustrative rather than
part of the suite. What *is* executed on every run of `validation/run_all_tests.sh`
is section 7's comparator, which reads both files for real.

---

## 7. Checking the two formats against each other

```sh
module load cesga/2020 gcc python/3.10.8          # h5py lives here
python3 validation/compare_json_h5.py <dir> [<dir> ...]
```

Each argument is walked for run directories. The walk is driven by the FILES:
both sides are inventoried up front — every HDF5 object and attribute, every
JSON leaf — and every item is struck off as it is compared, so a dataset added
to one format and forgotten in the other is reported without the script being
edited. Doubles are compared for EXACT equality after a `%.17g` round trip;
the two files are written from the same doubles in memory, so there is nothing
for a tolerance to absorb. It exits 1 on any mismatch, on a non-zero
`only-in-json` / `only-in-h5`, and on finding nothing to compare.

```
ok  : p10/run01: 930 compared / 0 mismatches (0 only-in-json, 0 only-in-h5,
                 3 equivalences, 1 divergences)
compare_json_h5: 24 results.json/results.h5 pair(s)
  27978 compared / 0 mismatches
  0 only-in-json / 0 only-in-h5
  72 documented absent/empty equivalence(s)
  18 documented divergence(s) (DBL_MAX <-> null, absent string <-> "", global.x)
```

`validation/test_compare_json_h5.py` is the comparator's own test: a hand-built
pair mutated one field at a time. Suite blocks **1v** (the per-rank JSON part),
**1w** (the merged files), **1x** (this comparator) and **1y** (the output lines
and the drop) are where all of it runs unattended.

---

## 8. Where the code is

| | |
|---|---|
| the switches | `src/input_module/input_module.c:509-560` |
| the shared CSV/text reader | `src/output/csv_table.c`, `include/output/csv_table.h` |
| HDF5 writer and merge | `src/output/output_hdf5.c`, `include/output/output_hdf5.h` |
| JSON writer and merge | `src/output/output_json.c`, `include/output/output_json.h` |
| the drop and the partial-merge report | `src/output/output_files.c`, `include/output/output_files.h` |
| the anytime record (rows, text file, accessors) | `src/output/anytime.c`, `include/output/anytime.h`; its hooks in `src/method_module/evaluationinterface.c`, `src/method_module/localsolvers.c`, the clock start in `scattersearch.f90`/`shade.f90`, the run lifecycle in `src/main_file.c` |
| the one caller of both merges | `merge_and_drop_outputs`, `src/main_file.c:60-` |
| the comparator | `validation/compare_json_h5.py` |
| the COSHADE telemetry records | `src/method_module/eSS/coshade_collective.c`, `include/method_module/eSS/coshade_collective.h` |
| the log lines that fill them | `printcoshadeadapt_`, `printcoshadesettings_`, `printcoshadereception_`, `src/output/output.c` |
| the output manifest: formats, deltas, file rules, checker | `validation/manifest/`, `validation/check_output_manifest.py` |
| the replay of the output layer against May 2026 | `validation/replay/` (`trace_record.c`, `trace_replay.c`, `baseline_b2/`, `allowlist_b2.py`) |
| the 2024 corpus check | `validation/check_2024_corpus.py` |

The divergence list is repeated in the two headers, which is where a reader of
either writer will be.

---

## 9. Against 2024: every difference, and why

"Before" means two things (decided by the user on 2026-10-17): the 2024
outputs, for formats -- the Jan-2024 saCeSS runs, written by the output layer
of 2023-10-31, and the Apr-Aug-2024 shade runs, written by that of 2024-03-19
-- and the May-2026 output layer, for a call-by-call replay. Every difference
between the four layers is below. Three instruments hold the list to the code:

* the format inventories (`validation/manifest/formats_*.tsv`): every format
  difference between two consecutive layers must be claimed by exactly one
  delta, and no claim may be stale (`test_output_manifest.py`, block 1om);
* the replay (block 1or): the same recorded calls, fed to this tree's
  `output.c` and to the May-2026 one, write the same bytes once the rules of
  `validation/replay/allowlist_b2.py` are applied, each rule one of the deltas;
* the 2024 corpus check (`validation/check_2024_corpus.py`): the 208 complete
  2024 run directories hold to the rules of the layer that wrote them.

The user's own analysis scripts were not available: only the library's own
outputs and tools are covered. The x of a sequential eSS or shade run was in
translated coordinates from March 2024 (D06) until the natural-coordinates
change (b16c038), which this tree includes: every x a run writes is natural.

| id | kind | commits | what changed |
|---|---|---|---|
| D01-HYPER-GANTT-OFF | removed | pre-git (between 2023-10-31 and 2024-03-04) | hyper_gantt_id&lt;N&gt;.csv and hyper_gantt.m stopped being written: printganthyper_ was commented out, initprintfile_ no longer named the file and the three hyper .m writers went. |
| D02-ADAPT-LINES-2024 | breaking | pre-git (between 2023-10-31 and 2024-03-04) | the saCeSS adaptation lines lost 'new config: solver %s, ... size DE, F, CR, Mt' and became 'new balance %lf, new size of refset %d, new ncounter %d'. |
| D03-COMBINE-OFF | removed | pre-git (between 2023-10-31 and 2024-03-04) | the hyper-heuristic COMBINE_M ESS/DE lines went (printcombine_). |
| D04-REFSET-DBLMAX | breaking | pre-git (between 2023-10-31 and 2024-03-04) | printrefset_ wrote a DBL_MAX member as the word DBL_MAX; since 2024-03 it writes the number %lf makes of it. |
| D05-M-NAME | breaking | pre-git (between 2023-10-31 and 2024-03-04) | the convergence plot is convergence_id&lt;N&gt;.m (delete_substring strips .csv); in 2023 it was convergence_id&lt;N&gt;.csv.m. graphs_message still prints convergence_id*.csv.m. |
| D06-SEQ-DETRANSLATION | regression | pre-git (between 2024-03-04 B1 and 2024-03-19 P24) | updateresultsess_ no longer detranslates the sequential best point: XSOLUTION, BEST SOLUTION and later /global/x of ScatterSearch and shade are in translated coordinates whenever log_scale meets a negative bound -- the Jul-Aug-2024 shade XSOLUTION already are. Fixed by natural coordinates (b16c038): no point is translated any more, so none needs detranslating. |
| D07-HYPER-GANTT-ON | added | pre-git (between 2024-03 and 2026-05) | hyper_gantt_id&lt;N&gt;.csv is written again, header and rows (hyper, coshade); no hyper_gantt.m. |
| D08-COMBINE-ON | added | pre-git (between 2024-03 and 2026-05) | the COMBINE_M ESS/DE lines are written again (hyper, saCDE). |
| D09-SOLUTION-PER-IMPROVEMENT | breaking | pre-git (between 2024-03 and 2026-05) | the worker logfiles lost their SOLUTION/XSOLUTION pair per improvement (the call in scattersearchfunctions.f90 is commented out); the pair is written once, by main_file.c, into logfile_id0 at the end of the run. |
| D10-SEQ-ESS-LOG | breaking | pre-git (between 2024-03 and 2026-05) | sequential eSS: the 'ID[0] - Iteration:' logfile lines went, a debug 'CALL initprintfile(...)' stdout line went, and one clock read changed from cpu_time to SYSTEM_CLOCK (wall time). |
| D11-TYPEBENCH-NSTUCK | breaking | pre-git (between 2024-03 and 2026-05); present in the first commit 50726f6 | &lt;typebench&gt; systemBiology became systemBiology_AMIGO / systemBiology_PETAB and the -nstuck command-line option went: a 2024 input does not run unchanged. |
| D12-GANTT-INT-CONV | value-fix | b1b4da2 | printgant_/printganthyper_ convert their int code with %d instead of %ld: same text. |
| D13-ADAPT-DE-FIELDS | breaking | 11d7242 | the three adaptation printers write the five DE parameters the Fortran always passed: ' gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d' ends each line. |
| D14-COSHADE-TELEMETRY | added | 33f3e2f,36f79af (output layer); 747f960 (the method's own stdout lines) | COSHADE ADAPT / SETTINGS / RECEPTION logfile lines, the 'COSHADE adapt:' stdout line, hyper_gantt rows for accepted adaptations, /settings and /reception in results.h5/json. |
| D15-SOLVER-VERSION | breaking | 2aef686 | init banner: '    Version solver : ' became '    Solver version : '. |
| D16-DEAD-SPANISH | breaking | 2aef686 | the per-iteration verbose lines were translated (iteracion/best-coste -&gt; iteration/best-cost); verboseiteration_ and verboseiterationfortran_ have no caller, so no run prints them. |
| D17-BANNER-LINES | breaking | 8f65fbc | bechmark_message prints an empty line after '* TYPE OF BENCKMARK ::' and after 'Number of parameters'; init_message prints the empty line after 'Local Solver' with its own printf (same text) and adds '    Num. Runs      : %d' when &lt;n_run&gt; &gt; 1. |
| D18-SUITE-HEADER | added | 8f65fbc,5afa698 | the header printed before each run of a sweep (BBOB/NIST suites, p&lt;fn&gt;/run&lt;NN&gt;). |
| D19-REFUSED-LINE | added | 8f924e1,2402be2 | 'EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations) : %ld' between EVALUATION FAILED and the f- line. |
| D20-NO-EVALUABLE-POINT | added | 59f59d1,5ac2317,c4844e1,e6762bf | a run that evaluated nothing says so: RESULT lines, 'fbest: none', EVALUATION FAILED (this rank), ERROR[48] on stderr and exit code 48. |
| D21-STDERR-WARNINGS | added | 99b196f,286ba05 | warnings on stderr where a plot or gantt file that cannot be opened or read used to end the run with exit(0)/exit(1). |
| D22-LS-AUDIT | added | 08183b6,81c0eac | LS_AUDIT=&lt;prefix&gt; writes &lt;prefix&gt;.rank&lt;N&gt;.csv, one row per local search; off by default. |
| D23-MAXTIME-ROW | restored | 8f65fbc (added) / 0275fac (removed) | from 2026-07-17 every rank &gt;= 1 of a time-bounded run appended a last convergence row (maxtime, last BestFx, last N_evals), embedded in results.h5/json too; it is gone again, as in 2024. The run's total time is /global/totaltime. |
| D24-BBOB-SUITE-VTR-LINES | breaking | 8f65fbc | bechmark_message prints no 'Value To Reach' lines for a *BBOB_suite benchmark. |
| D25-CLOSING-BANNER | breaking | fc96000 | fin == 3 without the target reached prints '[PROGRAM FINISHED] Stopped because a cooperating process finished.' instead of claiming the desired value was achieved. |
| D26-ESSM-VERSION-TEXT | breaking | cf3b58a | the eSSm banner reads 'eSSm - eSS with multiple configurations; shares the stopping signal, migrates no solutions' (was '... multiple configuration and without communications'); shade and coshade get a topology line instead of an unassigned pointer (74c12b2). |
| D27-HEADERLESS-SLAVE-CSV | regression | 99b196f (in), 936849d (out) | binaries built between 2026-08-28 23:22 and 2026-08-29 11:58 wrote no CSV header on slave ranks; no pinned binary of the authors' build tree falls in that window. |
| D28-MERGED-RESULTS | added | cfd0276,407c522,12d389b,1ea8d53,5c813cd,62a7e6c,8e95500,63fdb90,32da06c | results.h5 / results.json, the &lt;detail_output&gt;/&lt;hdf5_output&gt;/&lt;json_output&gt;/&lt;logfile&gt;/&lt;seed&gt; switches, the suite layout p&lt;fn&gt;/run&lt;NN&gt;; the master's convergence n_eval is -1 (64d7acf). |
| D29-ERRORS-EXIT-CODES | breaking | 296beb8,cc39730,9483db3 | refusals print ERROR[nn] with fprintf (no ': Success'); ERROR[52] for an output directory that cannot be created, ERROR[45] for a run directory path too long. |
| D30-VALUE-FIXES | value-fix | 6808907,9483db3,1ab82a8,a0001ae,3da5415,ac36d71,daa8907,94f5159,75baab7,e2700e0,2402be2,99b196f | sequential time-to-VTR and AVERAGE ITERATIONS; a NaN no longer wins the global best; the final refinement; VTR stamping; EVALUATION FAILED counting; the budget guard on by default and &lt;maxevaluation&gt; counted over the evaluating ranks (for saCeSS and COSHADE superseded by D40); /best/x detranslated. |
| D31-LOCAL-SOLVERS | added | 70bf844 | results.h5 root attribute and results.json run.local_solvers: the roulette pair of &lt;local_solvers&gt; as the parser stores it ("a,b"; "" for a fixed &lt;solver&gt;). COSHADE's /settings rows name the two arms by their position in this pair. |
| D32-SIBLING-PLOT-HEADERLESS | breaking | 286ba05 | hyper, saCDE and coshade: plot() starts the sibling &lt;rundir&gt;.m with rank 0's entry, which for a master is the run directory. b2 wrote the convergence() header and the prev_interpol helper, failed to read that directory and ended the run with exit(1) ('next_line: Is a directory'), so the file held only the header. 286ba05 skips the directory before anything is written: the run survives and the file holds the data, but not the header nor the helper it calls, so MATLAB cannot run it as written. Documented, not changed in this branch; a candidate fix is to write the header at the first entry that is a file. |
| D33-ANYTIME-RECORD | added | 42b2e07 (record and hooks), 3c0a646 (writers) | the anytime record: anytime_id&lt;N&gt;.csv per evaluating rank (time,n_eval,fx, flushed per row, dropped with the detail files), /worker_N/anytime/{time,n_eval,fx} in results.h5 and workers[].anytime in results.json; written outside output.c (src/output/anytime.c), so no format of the inventories changes. |
| D34-SHADE-NP0 | added | 6f4ad7d | HPCOPT_SHADE_NP0 (experimental): shade's initial population from the environment instead of its 18*nvar rule. When it applies, 'NP0 = &lt;n&gt; (HPCOPT_SHADE_NP0)' on stdout (shade.f90) and in logfile_id0 (printshadenp0_), and the root attribute / run key shade_np0 in results.h5/json; an invalid value is ERROR[68] at setup. Unset, nothing is written that was not before. |
| D35-LOG-SEARCH | added | feat/log-search (2026-10-20) | results.h5 root attribute and results.json run.log_search (i32, 0/1): the input's &lt;log_search&gt;, 1 when ScatterSearch/shade searched the sampling space itself. Every x of the file stays natural; a log-variant run also prints '* LOG SEARCH ENABLED: ...' on stdout, and its setup refusals ERROR[66]/[67] go to stderr. |
| D36-PLOT-SCALE-BY-DATA | breaking | fix/negative-cost-sequential (2026-10-23) | convergence.m of the MPI methods (matlab_plot_file, end of run): each axis is decided by the values it shows, in the .m -- Y log only when every cost the plot draws is &gt; 0 (plotted_fx: the best line and each rank's curve), X log only when every time it draws is (plotted_t). Both were log iff &lt;vtr&gt; &gt; 0, which gave linear axes to the campaigns' &lt;vtr&gt; -1e100 and log ones to negative costs under a positive &lt;vtr&gt;; the combined set(gca, 'YScale', 'log','XScale', 'log', ...) line is gone. |
| D37-VTR-BANNER-G | breaking | fix/negative-cost-sequential (2026-10-23) | bechmark_message prints &lt;vtr&gt; and the benchmark's default target with %.17g (was %.10lf): the PEtab default -DBL_MIN read as -0.0000000000, and -1e100 or -DBL_MAX as a 100- to 309-digit integer. The PEtab library's default is -DBL_MAX from its next rebuild (parpe_benchmarks.c). |
| D38-PERCENTAGE-NO-ROW | added | fix/negative-cost-sequential (2026-10-23) | percentage.m of a percentage.csv with its header alone (a rank that never migrated): one MATLAB comment line saying there is nothing to plot, and no plot. It was ' ];' with no 'porcent&lt;N&gt; = [' before it, after which every line of the .m read a porcent&lt;N&gt; nobody had set. |
| D39-PERCENTAGE-ROWS | value-fix | 1790c25 | percentage.m: every row of percentage.csv once, in order. b2 started each value at -1.0, the 'not read' mark, so it dropped a row whose BestFx or Percentage was exactly -1, and tested the values once more after the end of the file, so it wrote the last row twice. The same format strings; held by block 1ny and by the replay's digests (rule PERCENTAGE-ROWS). |
| D40-MAXEVAL-TOTAL | value-fix | fix/maxeval-total (2026-11-18) | saCeSS and COSHADE only: &lt;maxevaluation&gt; is the run's total over all ranks (see "/global/n_eval and &lt;maxevaluation&gt;"): the workers exchange their counts (tag 919) and stop on the total they know, the budget guard no longer latches on evaluations for them, a local search is capped to the worker's share of what is left whenever that share is below its cap, from the first search when E / W is below it (one configured with &lt;evalmax&gt; 0 stays uncapped), or skipped when the share is below its solver's floor (the final refinement is not capped, and keeps its &lt;evalmax&gt; / local_max_evals), and COSHADE's LPSR reads the same total. No format changes; their runs bounded by &lt;maxevaluation&gt; on more than one rank stop at a different count than before. Every other method is unchanged. |
| D41-MAXEVAL-BOUND | value-fix | fix/maxeval-bound (2026-11-19) | saCeSS and COSHADE only: &lt;maxevaluation&gt; holds inside an iteration too (see "/global/n_eval and &lt;maxevaluation&gt;"). From the end of the initial population to the start of the final refinement, budget_global_exhausted asks a gate before each evaluation of a worker, which refuses it once the worker's view of the run's total reaches the budget; the worker refreshes its view in the evaluation path as the budget left shrinks, the first worker to reach the budget sends its count flagged and the others stop on its signal instead of tripping, a worker whose gate finds that a peer has already stopped the solve (its tag-200 stop signal; the counts may never reach a worker that was silent across the crossing) refuses from that refresh on, and COSHADE's workers start from the exact total of the initial population (an MPI_Allgather). A refused evaluation is skipped as a time-guard refusal is: counted in EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations), not in n_eval; the guard still never latches on evaluations for them. The initial population, local searches already started and the final refinement are never refused. HPCOPT_BUDGET_DEBUG's end-of-solve line on stderr gains a '; bound: open, close, admitted, refused, skipped after close, refreshes, timed, blind checks, in searches, last s, unsent at close, seed view, stop seen, role, trip role' part (stop seen: 1 when a peer's stop signal made the rank a follower; role: none, crosser, follower or demoted at the end of the solve; trip role: the role the rank tripped the evaluation stop with, '-' if it did not; ', MISMATCH' when the gate counted more than the rank evaluated). No stdout or file format changes, so nothing for validation/manifest/deltas.py to claim; their runs bounded by &lt;maxevaluation&gt; on more than one rank stop at a different count than before. LSBUDGET_GLOBAL=0 turns it off. Every other method is unchanged. |
