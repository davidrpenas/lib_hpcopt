# Local-Solver Derivatives — Test Suite

Test pyramid for the derivative wiring (AMIGO / PEtab / VEP) and the local-solver
integration. Run the login-node layers with `bash validation/run_all_tests.sh`
-- from any directory and from a clean login shell, because every block loads
its own environment (see **Environment** below); the queue-dependent layers have
their own sbatch scripts.

**Components a tree may lack.** The public snapshot leaves out the libAMIGO
kernel and SRES, the VEP data, the PLANG PEtab problems and the result fixtures
of runs on them (README.md, "Components not included in the public
repository"). A block that needs one of them (1l, 1o, 1la, 3, 3s, 3t, 3p), or a
check inside a block (the B6 Jacobian alias of 1zv, the two AMIGO cases of
1i (fides.gn, fidesc.gn), the
VEP P1 cases of 1ls, the 2024 excerpts of 1om), asks `have_component` in
`run_all_tests.sh` (the Python tests apply the same rule); when the component's
own files are absent it prints `SKIP: <component> not in this tree` and passes,
and the run counts the skips before its last line. `--only` exits 77 when every block asked
for was skipped whole, which the `suite_*` ctest cases report as not run. With
`HPCOPT_SUITE_REQUIRE_ALL=1` each such skip is a FAIL: the gate of a complete
tree runs that way.

## Layer 1 — Unit tests (login, fast, no CORE binary)
`tests/unit/` (pytest, 17 tests). Test the *validators themselves* against
closed-form problems (Rosenbrock, Sphere, LinearLSQ) where gradient/Jacobian/
Hessian are known analytically, plus **negative tests** proving the gate rejects
a deliberately wrong gradient/Jacobian. A validator with a bug is worse than none.
- `test_references.py` closed-form providers · `test_finite_diff.py` FD +
  complex-step · `test_verify.py` gradient/Jacobian/Hessian verifiers + LSQ
  identities · `test_negative.py` gate has teeth · `test_points.py` battery ·
  `test_runner.py` · `test_report.py`.
- `test_plot_convergence_vtr.py` (2026-10-23): `tools/plot_convergence.py` draws the VTR line only near the data --
  the campaigns' `<vtr>` -1e100 stretched every linear axis (negative costs, costs reaching 0, ranges under 50x)
  down to -1e100.

### Layer 1b — Local-solver budget clock (login, fast, no CORE binary)
`test_ls_budget_clock.c` links the real `ls_budget.c` **without `-DMPI2`** and
checks that the budget origin is a reading of the same clock the guard uses:
the mark overwrites an unwritten `initTIME`, a freshly marked run sees its whole
budget and is not stopped on its first evaluation, a shifted origin does stop it,
and no `maxtime` still means no time-based stop. Only the seven MPI methods used
to write that field, so in the sequential build every local search subtracted
whatever `malloc` had left there — ScatterSearch + fides gave 645 local searches,
all `-7 budget_exhausted` at `niter=1`, and on AMIGO B2 the run finished at 1674
instead of 1130. Case 10 holds the GLOBAL guard's estimate of one evaluation --
twice it is the reserve the guard keeps before `<maxtime>` -- to the global calls:
a local search that evaluates without calling the guard (nl2sol, fides, NLopt,
CMA-ES) must not enter it. 60 ms evaluations, a 1.5 s search, then the first
interval timed after it: the estimate read 0.17 s there before 2026-10-21, and
the run latched the time guard that much early. Case 11: the evaluation that ends a
local search -- the re-evaluation of its result in `ssm_local_filters`, the final
refinement's in `finalize_algorithm`, both armed by `lsbudgetendofsearch_` -- is made
inside the reserve when the per-evaluation estimate says it ends by `<maxtime>`: 2 s
before the limit the latched guard refuses an ordinary evaluation and makes the armed
one, once; 1 ms before the limit it refuses it too, and an evaluation budget is never
stretched. The block asserts that both callers arm it as the statement right before
that evaluation. Case 12: an evaluation that computes derivatives is not started when the
time left before `<maxtime>` is shorter than the last one of the same kind took in this run
(`ls_budget_deriv_refuse`, `ls_budget_deriv_done`): the first of a run is made, the length
is recorded, the next one with less time left is refused, a Jacobian is not refused by a
gradient's length (per kind), `budget_global_reset` forgets the lengths (per run), and a run
with no `<maxtime>` is never refused one. The block asserts that `calcj_`, `fides_eval_cb`
and `fitnessfunction_nlopt` ask before their objective call and record the length after it
-- the one evaluation in flight at `<maxtime>` used to carry a run past it by its whole
length: PLANG 4.0.0 fides.gn 141-160 s, B2 nl2sol.dn2gb 187 s. Case 13: the run's deadline
for an evaluation IN PROGRESS, `ls_budget_deadline_passed` -- the question
libAMIGObench.so asks while a CVODES solve runs -- says yes from `<maxtime>` on, on the
guard's own clock and start (read at each question), only while a run has armed it,
never without a `<maxtime>`; `ls_budget_deadline_take_stop` hands that yes to the
evaluation entry point once. The block asserts that `execute_Solver` arms it before the
method and disarms it after, and that `amigo_dl_open` hands it to the library's
`amigo_set_time_guard` (block 3t runs it end to end).
The guard's EVALUATION latch depends on the method since 2026-11-18 (cases 8d', 8f',
8h', 8i' and 8j', beside 8d, 8f, 8h and 8i as they were): for every version but saCeSS
(3) and COSHADE (8) -- CeSS, aCeSS_dist, eSSm, hyper, saCDE, the sequential
ScatterSearch and shade, and a process no MPI solve has configured -- it latches at
`calls * evaluating ranks >= <maxevaluation>` exactly as before, saying EVALUATIONS;
for saCeSS and COSHADE it never latches on evaluations, whatever the rank count, and
still latches on time, because their stop sees the run's total and decides it alone
(blocks 1bt and 1me). What each case holds: 8d' every version at one rank, unnamed;
8h' CeSS (1) and the two at 1-4 ranks, unnamed (so `evaluating_processes` is NPROC);
8i' the two with an enormous `<maxtime>`; 8j' every method NAMED in the fixture as a
run names it (`eSSversion`) and configured as `chargecooperativeparametersfortran_`
configures it, the five unchanged MPI methods at 2, 3 and 4 ranks and the two
sequential ones never configured: `evaluating_processes` is NPROC - 1 for saCeSS,
hyper, saCDE and COSHADE and NPROC otherwise, the latch is at
`ceil(maxevals / evaluating ranks)` for the unchanged methods, and at 99 % of the
budget their guard reads the clock on every call (the evaluation fraction of the
clock-read schedule), while saCeSS and COSHADE do not latch and read it at most twice
in five calls there.

Case 14 holds the bound inside an iteration of saCeSS and COSHADE (since 2026-11-19;
`ls_budget.c`, "THE BOUND INSIDE AN ITERATION") without MPI. The block builds the test with
`-fopenmp`, as every real build compiles `ls_budget.c`; without it 14c is skipped and said.
(a) Before `budget_count_open` nothing is refused, even past E, and the gate counts nothing.
(b) After it, with a view of 900 of E 1000, exactly the 100 evaluations left are admitted and
the other 900 refused; a refusal sets no latch and is a skipped evaluation; the worker whose
own evaluation took its view to E is the crosser and trips the stop at a view of E, not below
(`budget_count_trips`, the rule the stop test calls); rank 0 never trips. (c) An OpenMP team
of 4 threads admits exactly `max(ceil((E - v) / W), s)`, its share, and no team thread
refreshes, probes or sends. (d) A local search's window (`budgetcountsyncview_`) admits
every evaluation of the search and the one that ends it, and the gate counts none; a search
skipped for want of budget closes it. (e) A worker spent at open refuses; after
`budget_count_close` everything is admitted and nothing counted. (f) For every other
version the open changes nothing and every counter of the bound stays 0. (g) A time-bound
run (E 1e12, `<maxtime>` 30) admits 1e6 evaluations with no refresh, no timed refresh and no
send. (h) A spent gate refuses
with no `<maxtime>` as well, and it is asked before the time guard's verdict: with `<maxtime>`
100, 10000 refusals leave the guard's samples and estimate where they were. (i) With
`LSBUDGET_GLOBAL=0` nothing is refused past E, no role is taken after a flagged count, and a
view >= E trips. (j) On a spent worker the evaluation that ends a local search is refused
outside a window and admitted inside one; when the time guard latches 2 s before `<maxtime>`,
the gate takes back the admission the verdict refused (it counts exactly the evaluations
made), and the end-of-search evaluation is still made once (case 11). (k) saCeSS's blind
estimate: until a worker has heard from every other worker its gate counts each unheard one
as having made what it made itself at open; while that reaches E it refuses without becoming
spent and answers a view >= E to a local search (a budget skip); it admits again once it has
heard from them, and not before: the estimate does not expire. (l) A flagged count makes a follower at once,
whatever its own view: spent, it trips no stop, its local search sees a view of E, and it
sends no further count but a final one. (m) A crosser sends every count flagged; a flagged
count from a higher rank leaves it the one that trips, one from a lower rank demotes it.
(n) With E 1e5 and no `<maxtime>`, after a re-anchoring with progress the timed refresh is
armed, and the first admission after its deadline refreshes by time. (p) A crosser that
trips the stop and then decodes a lower crosser's flag ends the solve demoted, but its trip
role, latched by the final count's exchange, stays crosser, and the end-of-solve line says
`role demoted, trip role crosser`; a follower that did not trip has no trip role. (q) A
worker the run has left behind: with a stop probe registered (as
`initcooperativestoppingcriteriaess_` registers `peer_stop_arrived`) the gate asks it at each
refresh and, once the worker has refreshed, before a local search -- never on the fast path,
never once spent, never before a search ahead of the first refresh (the search opens) and
never in a time-bound run (E 1e12: 100000 admissions and a search, 0 asks, the search's
window opens, nothing held); once it answers that a peer has stopped
the solve, the worker admits up to its next refresh and refuses the rest, is a follower with
no flag that does not trip and whose local search sees a view of E, and the end-of-solve
line says `stop seen 1, role follower, trip role -`; a blind worker finds it at its
re-check; a crosser stays a crosser. (o) `configure` resets every field of the bound, the
stop probe included. The block also checks the call sites from the sources: in
`sacess.f90` and `coshade.f90` the statement before each `CALL finalize_algorithm(` is
`if (common_vars%fin .GT. 0) CALL budgetcountclose(common_vars%nfuneval)`, and
`CALL budgetcountopen(` is there exactly once, after the last init call and before the main
loop; `budgetcountopen`, `budgetcountclose` and `budgetcountholding` are called from those two
files and `adapt_slave` only, and the gate from `budget_global_exhausted` only; `adapt_slave`'s
adaptation request tests `budgetcountholding()`; the `evals_reached` statement of
`asynchronousstoppingcriteriaess_` calls `budget_count_trips(total, ...)`; and the stop
probe is wired: `initcooperativestoppingcriteriaess_` registers `budget_stop_probe`
(`peer_stop_arrived`) after it posts the tag-200 receives,
`finalizecooperativestoppingcriteriaess_` clears it before it frees them, and `gate_refresh`
and `budgetcountsyncview_` ask it.

`test_init_population.c` (phase 11, Task 1) links the shipped
`src/method_module/init_population.c` against the vendored GSL and no MPI, and
covers the population COSHADE shares between every rank: columns `1..n_s` Sobol,
`n_s+1..2n_s` the opposition of the uniform region, the rest uniform, and the
last `n_given` the caller's own probe columns, left untouched. The Sobol
columns are asserted against the values GSL's 3-D generator is documented to
produce (0.5,0.5,0.5 / 0.75,0.25,0.75 / 0.25,0.75,0.25, scaled into the box),
not against a recording of this build's output -- a reference the generator
itself produced would stay green through any change to it. Two more cases pin
the block-Sobol path taken above 40 dimensions (the coordinate permutation is a
permutation, every block is covered) and determinism: the same seed twice gives
the same matrix bit for bit, a different seed does not.

`test_coshade_dispatch.c` (phase 11, Task 5) covers the bookkeeping of the
collective evaluation without MPI: blocks of rows go out from the head of the
matrix, the master claims single rows from the tail, and the two walk towards
each other. What it asserts is the property the run depends on and that a log
cannot show -- **every row is evaluated exactly once**, no block ever crosses
the tail, the probe columns are never handed out a second time, and `done` is
reached and stays reached. A double-evaluated row would only show up as a
budget that ran out early; a skipped one as a population with an uninitialised
column.

### Block 1ms — Open MPI's session directory (login, needs mpirun, not the CORE binary, ~10 s)
Unless told otherwise, Open MPI 4.1.1 puts each mpirun's session directory under `$TMPDIR`. That directory holds what the
ranks map and lock inside `MPI_Init`:

- the PMIx data store's shared-memory and lock segments (`pmix_dstor_ds21_*/smlockseg-*`,
  `initial-pmix_shared-segment-0`);
- `hwloc.sm`;
- `contact.txt`.

The suite's `TMPDIR` is on Lustre, because `/tmp` differs between login nodes. On a loaded login node a launch through
Lustre now and then dies inside `MPI_Init`:

- the error is `OPAL ERROR: Unreachable in file pmix3x_client.c at line 112`;
- mpirun gets SIGPIPE (rc 141), and the run writes no `out/` folder.

Measured on 2026-11-24 (load about 30), block 1om's 3-rank hyper run died:

| TMPDIR | `OMPI_MCA_orte_tmpdir_base` | launches that died |
|---|---|---|
| Lustre | unset | 2 of 30 |
| Lustre | `/tmp` | 0 of 30 |
| `/tmp` | unset | 0 of 80 |

Two full suites with `TMPDIR` on Lustre each lost one mpirun this way: hyper in 1om, then CeSS in 1or.

These numbers point at the session directory on Lustre (the pooled launches that did not use Lustre: 0 of 110), but they
do not prove that the variable alone removes a flake this rare. So the relaunch in blocks 1bt, 1me and 1mh stays as a
fallback.

**The fix.** `validation/ompi_session_dir.sh` is a sourced helper, and `run_all_tests.sh` sources it near the top,
before the `--only` dispatch. So a full run, `--only` and the `suite_*` ctest cases all get it. The helper exports
`OMPI_MCA_orte_tmpdir_base=/tmp`, with these exceptions:

- a value the caller gave `orte_tmpdir_base` is kept;
- if the caller set `orte_local_tmpdir_base`, `orte_remote_tmpdir_base` or `orte_top_session_dir`, nothing is
  exported. Open MPI refuses `orte_tmpdir_base` next to either of the first two, and then every launch exits 1;
- inside a SLURM job nothing is exported. There `TMPDIR` is already the node's local scratch: FT3's task prolog sets
  `/scratch/$SLURM_JOB_ID`;
- if `/tmp` is not a writable directory, the variable is left unset, and this block fails.

`OMPI_TMPDIR_ORIGIN` records which of these applied.

The same helper is sourced by the scripts that launch mpirun outside the suite:

- `cmake_equivalence_run.sh`, the ctest case `cmake_h5_compare`;
- `test_mpi_requests.sh`;
- `replay/record_fixtures.sh`;
- the login dry runs of `job_json_xml_e2e.sh` and `job_parallel_matrix.sh`.

Only Open MPI's own directory moves. Every file a block writes stays under `TMPDIR`, except this block's control
directory, which it creates under the base and removes on any exit. Open MPI removes a job's directory when the job
ends normally: `MPI_Finalize`, `MPI_Abort`, or SIGTERM to mpirun. Two cases leave an entry under
`<base>/ompi.<host>.<uid>` on that login node's `/tmp`:

- a SIGKILLed mpirun leaves its whole `pid.*` directory;
- an MPI binary run without mpirun (a singleton) that exits without `MPI_Finalize` leaves an empty `jf.*` directory.

Before the change, both went under the caller's `TMPDIR`.

**What the block holds.** First the file system: `stat -f` on the base must not report Lustre or another network file
system. `/tmp` on the FT3 login nodes is `ext2/ext3`. A caller's value is checked the same way.

Then, on a 2-rank launch of `sh` with a fresh `TMPDIR`, each rank reports while the job is alive:

- both ranks' `OMPI_FILE_LOCATION` must be under `<base>/ompi.*`;
- both ranks' `PMIX_SERVER_TMPDIR` must be under `<base>/ompi.*`;
- nothing at all may exist under the launch's `TMPDIR`.

Paths are compared with repeated slashes squeezed, because Open MPI joins a base of `/tmp/` into `/tmp//ompi.*`.
`PMIX_SYSTEM_TMPDIR` still names `TMPDIR`, but Open MPI writes nothing there. That is what the third check shows.

**The control.** A second launch drops the variable (`env -u`) and gets a `TMPDIR` of its own under the base, so it does
not go through Lustre either. Its session directory has to land under that `TMPDIR`. This shows that the variable is
what moves the directory, and that the checks above can fail.

**When the block skips.** It prints a SKIP when the helper left the variable alone and neither base variable is set:
inside a SLURM job, or when the caller set only `orte_remote_tmpdir_base` or `orte_top_session_dir`.

**Tried on 2026-11-25** with `--only 1ms` and `TMPDIR` on Lustre:

| case | result |
|---|---|
| the default | green |
| a copy of the script without the `export` | FAIL: the variable is unset |
| the variable set but not exported, so the block sees a value and mpirun does not | all three launch checks FAIL, listing `pmix_dstor_*`, `hwloc.sm` and `contact.txt` under `TMPDIR` |
| a caller's `/tmp/` | kept, green |
| the full suite from this branch, built (binary identical to master 92de169's), `TMPDIR` on Lustre, no Open MPI variable in the environment, load about 8 | `>>> LOGIN-NODE SUITE: ALL GREEN`, 3885 ok, no pmix error, no relaunch note |

That last load is lower than the measurement's (about 30), so the suite run shows the setting holds everywhere and
breaks nothing. It does not measure the flake again.

### Block 1bt — saCeSS and COSHADE: `<maxevaluation>` is the run's total (login, needs mpicc and mpirun, ~1 min)
For saCeSS (version 3) and COSHADE (version 8) only. `test_budget_total.c` links the
real `ls_budget.c` **with `-DMPI2`** and runs on 2, 3, 4 and 8 real ranks
(`mpirun --oversubscribe`). Each worker stops on evaluations when its VIEW of the run's
total -- its own count plus the last count every other rank sent it (`budget_count_sync`,
tag 919) -- reaches the budget; counts are absolute and merged with max, so the view is
a lower bound and no rank can stop early. The test drives the exchange as the two
methods do: uneven workers, a long "local search" now and then, a stop message from the
worker that trips (a worker that finds one does not trip itself), a rank 0 that does
not evaluate in the loop (COSHADE's probe and tail rows reach the workers through the
open's Allgather),
execute_Solver's end of solve (barrier, sentinel drain, `budget_count_end_solve`), and
two solves in a row. Per solve it holds: every call of the exchange follows the send
rule, checked from the outside -- with the view v the call returns, the stride is
`max(1, floor((E - v) / (4 W)))`, and the call sends this rank's count to every peer
that is not busy (counting the busy ones as skipped) exactly when the rank has made at
least a stride of evaluations since its last send by the rule, or when it is the final
count of a rank that tripped, and otherwise sends nothing; the run spent at least
`<maxevaluation>`; at most E + sum over ranks of (longest iteration + most evaluations
held unsent at a check, by the test's own record of the rule, not by what `ls_budget.c`
says it sent); with two workers or more, the workers sent each other counts and
received them; no rank knows more of another than that rank made; a budget no run
reaches (1e12, a time-bound run) makes the workers send and receive no count at all; no
request is live and no message of any tag is left after the drain; the next solve
starts from a view of zero; rank 0 is sent no count. The intended form of the bound, E +
sum over workers (2 * longest iteration + stride of the last send) + rank 0's count, is
printed as an `info:` line: it also assumes every count sent before the deciding check
has arrived by then, which the harness cannot promise. Tried on 2026-11-18 at np 3 and
4 with mutated copies of `ls_budget.c`: one whose stride never fires
(`stride = c_maxevals`) and one that never sends passed this test before the send rule
was checked, and fail it now; one that never receives failed the upper bound before and
now fails it and the exchange check as well. And for CeSS, aCeSS_dist, eSSm, hyper and
saCDE, and for saCeSS and COSHADE without a finite budget, before and after those solves
in the same processes: the exchange is off -- the view is the rank's own count, nothing
is sent or received, no request is live. Before this, the stop of saCeSS and COSHADE was
`own count * evaluating ranks`, which ignores what the other workers did: on BBOB f15
(E 3000, np 2-4, master f5f2961; block 1me's input up to `<iterprint>`, 7 and 6 runs)
saCeSS ended at 0.45-1.00 of the budget, always below it, and COSHADE at 0.69-1.46; the
other methods keep that stop. Each launch that dies inside `MPI_Init`
(Open MPI's PMIx start-up; see block 1me, and block 1ms for the cause) is made once more, with a `note:` line.

Since 2026-11-19 the harness also holds the bound inside an iteration; its header lists
every assertion. Assertions 0-8 keep their numbers and run in the between-iteration mode,
where only the exchange is exercised and a worker the bound holds makes no iteration. 0 now
includes the crossing rule (a crosser sends its count at once to every peer; every count a
crosser sends is flagged, and no other); 2's ceiling is max(E, I) + sum over ranks of
(longest iteration + U), I the total at open, because the initial population is never cut;
4 leaves out the open's Allgather; 7 checks COSHADE's open, which replaced rank 0's one
send: right after it every view is the exact total of the initial population, and when that
total is at least E rank 1 is the crosser and every other worker a follower, with no
message. In the in-path mode (9-15) every evaluation of an iteration of K (10 or 1000) is
asked of `budget_global_exhausted`, with E in {100, 1000, 1e5} and a busy cost of 0 or 2 us
per admitted evaluation, plus seeded solves at E 10 where I >= E: 9, E <= the run's total
and, at 2 us, total <= max(E, I) + E/4 + 10 W (at cost 0 the 4-CPU login quota deschedules
ranks more than they run, so the total is printed); 10, nothing is refused before the open;
11, a local search's window admits its evaluations and the one that ends it, and the gate
counts none; 12, a time-bound run (E 1e12) makes no refresh, no timed refresh and no send;
13, 1 <= T <= W workers trip, through the shipped `budget_count_trips`, and T = 1 when
COSHADE's open alone reaches E; 14, every solve starts clean; 15, with `LSBUDGET_GLOBAL=0`
nothing is refused and every worker whose view reaches E at its stop test trips; 16, at np
3 or more, versions 3 and 8, E 1e5, with the stop probe registered as the methods register
it: the last worker stops the run right after the open (a stop signal, no count), and every
other worker, once the signal has reached it, runs an iteration through the guard with a
view far below E that no count will correct -- it admits no more than up to its next
refresh and refuses the rest, a follower with no flag that does not trip (without the
probe it admitted all of it); 17, at np 3 or more, COSHADE, E 1000: rank 2 crosses, trips
and sends its stop signal, and only then does rank 1's flagged count reach it (the harness
sends it once the signal has arrived, and rank 2 waits until `MPI_Iprobe` shows it queued):
the drain of rank 2's final count decodes it, so rank 2 ends the solve demoted, and its trip
role, latched before that drain, is crosser -- the order that keeps 1me/1mh's "stoppers are
crossers at the trip" from failing a correct stopper. The
histogram of T over 200 solves at np 4 is printed (T = 1, 2, 3 in 164, 30 and 6 solves at
c62fb82). Open MPI 4.1.1 here answers an `MPI_Iprobe` before it progresses, so the first
probe after a stretch without MPI calls can miss counts that have arrived: the count drain
in `ls_budget.c` stops after three empty probes (`BUDGET_DRAIN_EMPTY`), and so does the
harness's check for leftover messages. Stopping at the first empty probe, a drain after 100
ms without MPI calls received 0 of 40 waiting counts at np 4 and 0 of 120 at np 8, and in
the in-path mode T = 1 held in 58 of 200 solves at np 4 instead of 166, with an overshoot
of up to 93 evaluations instead of 4.

### Block 1na — Natural coordinates (login, fast, no CORE binary)
The log scale is used ONLY to draw new points (internal note 2026-10-16-natural-coordinates-design); every point that
exists is in the problem's natural coordinates. `test_sampling_space.c` links the shipped
`src/method_module/sampling_space.c` and holds it to the table of variable kinds: a linear variable keeps `[lb, ub]` and
the identity; `lb > 0` gets `[log lb, log ub]` (bit for bit the value the old `converttolog2_` computed, which is
what keeps B1/B2/B4/B5 bit-identical) and the map `exp(y)`; `lb == 0` gets `[log eps, log ub]` with
eps = 2.220446049250313e-16 (MEIGO's eSS rule; the old `EPSILON_LOG = 1e-6` inverted B3's ten `[0, 1e-7]` boxes),
log-uniform and never pinned at `ub`; `lb < 0` gets the shift `1 - lb` and `[log(lb+s), log(ub+s)]`; and a log box
that is empty, inverted or not finite (PLANG v3.0.1+'s `-1e24`/`-1e25` sentinels, whose shift loses its 1 so that
`lb + s == 0`; `ub <= eps` with `lb == 0`; degenerate, infinite or NaN bounds) falls back to linear over `[lb, ub]`,
counted, and said once on rank 0 with each variable and its box. Every draw lands in `[lb, ub]` up to the
rounding of `exp(log(.))`: a corner draw can be `(1 + |log(ub + s)|) * eps * (ub + s)` outside (up to 27 ulps of
the bound on the shipped boxes), the generators do not clamp, and the evaluation-time correction puts the point
back, as it did before; the test allows twice that bound and prints the largest excursion it saw. The boxes of the
shipped inputs are read from `../inputs` and checked against the counts a scan of them gave on 2026-10-17: B2, B3,
B6, PLANG 3.0.0, 3.0.1 and 4.0.0, BBOB, both corner draws of every log variable included.
`printtranslationmassage` is stubbed and counted: the banner is printed when some variable is shifted, on rank 0.
A bound that is not finite is refused at setup with ERROR[61], naming the variable, with or without
`<log_scale>` (`case_nonfinite`): no point can be drawn in such a box, and the parser accepts an infinite side.

`test_box_check.c` -- HPCOPT_CHECK_BOX: inert when off; on, ERROR[60] (exit 60) at the first point outside
`[lb, ub]` with the method, the site and the variable; a NaN is outside, a bound is inside; the global evaluation
entry checks after `DE_correction_bounds`/`DE_correction_bounds2` (an outside point is corrected and passes), the
dhc/misqp entry has no correction (the same point aborts), and the start point of a local solver is checked in
`call_local_solver`. The switch has a second half in the map of the sampling space (`test_sampling_space.c`,
`case_map_check`): every point G (`hpcopt_sampling_to_method_`, the natural variant) hands back must lie in
`[lb, ub]` up to twice the map's own rounding, so a point of another space handed to a generator is refused where
it is born; the switch is
read once at setup. The corner draws of the sampling space -- which land outside `[lb, ub]` by rounding -- reach
the objective inside the box exactly, after the entry's correction. `hpcopt_correct_point_` is that correction on
its own (COSHADE's master applies it to the initial rows its workers evaluated): for both bound rules it gives
the point the objective saw, bit for bit. misqp is held to the box in block 1c: `test_misqp_fd.f90` takes the
finite-difference step backwards at a point on the upper bound (the objective is never asked for a point
outside, and the difference is still the derivative); in a box narrower than the step on both sides it takes
the larger room left, to the bound exactly, and a fixed parameter (`lb == ub`) is not evaluated at all --
derivative 0 -- in the serial helper and in the OpenMP one AMIGO takes (`misqp_fd_direction`, the rule both
share); and `misqp_clamp_iterate` puts a coordinate of MISQP's
iterate that the library left a few ulps outside back on its bound, bit for bit (block 1na asserts that
RUN_MISQP applies it before the iterate's value and before its gradient). `test_dhc_denormalise.f90` holds dhc's
map from its unit box back to the problem's, `dhc_denormalise` (extracted verbatim from `dhc.f90`), to three
PLANG 3.0.0 pairs of bounds for which `(XU-XL)+XL` rounds above `XU`: every mapped point stays in `[XL, XU]` and the
two corners land on the bounds exactly.
Source assertions pin the 2 + 9 objective calls
of `evaluationinterface.c` and `localsolvers.c`, each after a check in the same function.

`test_natural_eval.c` -- the objective sees the point the search holds, bit for bit, at the three evaluation
entries (both bound rules of `callfitnessfunctionfortranopenmp_`, and the dhc/misqp entry), and the caller's point
-- one inside the box -- comes back untouched; the setup leaves `min_dom`/`max_dom` as the input declared them,
and the TRANSLATION ENABLED banner is printed only when some variable is shifted for sampling. A forward guard,
not a RED test: the entries before b16c038 translated only when the old setup had set `bench.translation`, and
this test builds its experiment by hand, so it passes on them too. `test_generator_natural.f90` (with
`test_generator_natural_main.c`) runs `create_init_solutions`, extracted verbatim from `scattersearchfunctions.f90`,
on the real `common_functions` draws, the real `sampling_space.c` map and the scripted RNG of
`test_donor_stubs.c`: every point natural and inside `[lb, ub]` up to rounding, B3's `[0, 1e-7]` log-uniform (42 %
of the points below 1e-12), a four-decade box with half its points below the geometric mean; and with
`<log_search>` 1 every point stays in the sampling box where it was drawn (uniform there: 42 % of B3's below
`log 1e-12`; the shifted `[-5, 3]` never negative). Source assertions:
no translate/detranslate code in `src/`, `include/` or `benchmarks/nist`, comments included (no file is
excepted: `src/dump_config.c`, whose header named `bench.translation`, was corrected at the integration), no Fortran caller of
`converttolog*`/`converttonormal*`, each of the 13 generator calls followed by G (`hpcopt_sampling_to_method`),
no other call of it anywhere in `src/` or `benchmarks/`, and the old `hpcopt_sampling_to_natural` gone by name.
THE TWO-MAP RULE of `<log_search>`: every C function of
`evaluationinterface.c` and `localsolvers.c` that calls the objective asks `hpcopt_eval_point` (E) first --
the global entry, dhc's and misqp's entry, nl2sol's four calls, cmaes, fides' callback, fidesc's two
evaluations (`fidesc_eval_cost`, `fidesc_eval_full`) and NLopt's
`fitnessfunction_nlopt` and `fitnessfunction_nlopt_dfo` -- since 2026-10-22 every one, so no wrapper of a solver the
log variant refuses is left -- and the refusal's list is exactly dhc, nl2sol.dn2gb, nl2sol.dn2fb, misqp, nlopt.SBPLX,
nlopt.BOBYQA, nlopt.PRAXIS, nlopt.LBFGS, nlopt.VAR1, cmaes, fides, fides.gn, fidesc, fidesc.gn, every local solver an
input may name;
`calcj_` applies the chain rule to the Jacobian it copied, `fides_eval_cb` and `fidesc_eval_full` to the gradient
they copied and to the Jacobian before the Gauss-Newton product;
`savehdf5point_` and `updateresultsess_` map the method's point before
anything reads it and nothing else calls the output map; N only in `loadinitpoints_` and `run_localsolve_nist` (a NIST
start point, block 6f); the method box only in `chargebounds_`/`chargeboundsnconst_`, `NL2SOL_pe`,
`run_localsolve_nist` and the checker. `check_logbox_bounds.awk` holds the log-box bounds
`xl_log`/`xu_log` to the draws: every Fortran statement that names them is a declaration or dummy list, their
ALLOCATE/DEALLOCATE, `hpcopt_sampling_box`, a generator call, or a call that hands them on as bare arguments to
a routine whose dummies carry the same names. What natural coordinates left without a caller is asserted gone,
by code shape: the four log-box converters and their `EPSILON_LOG`, `initializebenchmarks*_`, the global entry
`callfitnessfunctionfortran_`, the Fortran `log_var` plumbing and `log_vector`. The greps over `src/` skip binary
files (`-I`): the in-tree Makefile build leaves its objects there.

`test_log_search.c` -- `<log_search>` (internal note 2026-10-20-log-search-design): the maps of the sampling space per
kind of variable (LOG with `lb > 0`, with `lb == 0` on `log eps`, with a shift; LINEAR; FALLBACK). In the natural
variant E, N, dx/dy, the Jacobian scaling, the method box and the output map do nothing -- the same memory, the same
pointer. In the log variant E is `hpcopt_sampling_map`'s expression bit for bit, put on `[lb, ub]` at the box edges,
a NaN stays a NaN, `E(N(x))` is `x` to the rounding of `exp(log(.))`, and the output map passes the no-point
sentinel (`DBL_MAX`) through. The chain rule of `calcj_`, `J_y[:, j] = J_x[:, j] dx_j/dy_j`, is held to central
differences of a residual vector through E, in y. G (`hpcopt_sampling_to_method_`) is A's map bit for bit in the
natural variant and the identity in the log one; with `HPCOPT_CHECK_BOX=1` a point of the other space handed to it
ends a forked setup with ERROR[60] at G. The refusals: 37 configurations through `hpcopt_log_search_refusal`
(ERROR[66] for another method, `<log_scale>` 0 and integer variables; ERROR[67] for each of `<solver>`, `<finish>`
and `<local_solvers>` naming a solver off the log variant's list -- ipopt, as every local solver an input may name
is on it since 2026-10-22, each accepted in every slot; the cause names the fourteen, whole; nothing with
`<local_search>` 0 or `<log_search>` 0) and eleven forked setups (exit code, the cause on stderr); an accepted log
variant prints its stdout line, the natural
variant nothing new. The two objective entries: in the log variant the objective gets E of the method's point, which
the caller keeps, corrected in the method's box (a combination past `b` lands on `b`, its image on `ub`); in the
natural variant the method's point itself, bit for bit. With `HPCOPT_CHECK_BOX=1` the method's point is held to
the sampling box before E (dhc's entry) and a local solver's start point too (`call_local_solver`), each refusing
a natural point handed in as the method's, at its own site. In the suite block (not under ctest) `chargebounds_`,
`chargeboundsnconst_` and `loadinitpoints_`, extracted verbatim from `structure_paralleltestbed.c`: the sampling box
and `N(x0)` (its `fx` kept) in the log variant, `[lb, ub]` and `x0` bit for bit otherwise.

`test_misqp_log.f90` (with `test_misqp_log_main.c`) -- misqp in the log variant differentiates in y: RUN_MISQP
hands MISQP the method's point and box and evaluates through `callfitnessfunctionfortranopenmp2_`, which applies E,
so `evaluate_gradient` (extracted verbatim with `misqp_fd_direction`) gives the derivative of `y -> f(E(y))` with no
chain rule of its own. Against the shipped entry, guard and sampling space: the finite-difference gradient agrees
with a central difference of `f(E(y))` in y to 1e-5 on a LOG, a shifted LOG and a LINEAR variable, one evaluation
per coordinate, every point the objective is handed natural and in `[lb, ub]`; the natural variant gives
`d f / d x`.

`test_transform_norm.f90` -- the normalisation of the stage-2 distance filter of `ssm_local_filters`
(`transform_norm`, extracted verbatim from `localsolver.f90`): two points, one on its lower bound and one `d` from
it, are `d / (ub - lb)` apart once normalised, on a box with `lb > 0` and on a log box with `lb < 0`; `lb = 0` and the
degenerate boxes give what they always gave. Until 2026-10-21 a coordinate equal to its lower bound was sent to 0
and every other one to `x / (ub - lb)`, which moved a point on a nonzero bound by `lb / (ub - lb)`.

`test_shade_natural.f90` (with `test_shade_natural_main.c` and `test_shade_natural_stubs.c`) runs
`combine_shade`, `calc_CR_F` and `create_adapt_vars`, extracted verbatim from `shade.f90` and again from
`coshade.f90`, on a population where every member satisfies x2 = x1 + 10, with CR = 1, F = 0.5 and a box
`[1, 1000]` under `<log_scale>` 1. current-to-pbest/1 is affine in the points, so a child built in natural
coordinates satisfies x2 = x1 + 10 too and one built in the log box does not; every child must also stay in
`[1, 1000]`. A second case puts the archive of replaced parents in play, full for NP = 8 and natural like the
population, with a third variable that tags where the second donor came from (500 in the population, 400 in
the archive, so a child has x3 = 500 or 550): an archive read in another space breaks the tag and x2 = x1 + 10,
and at least one child must take an archived donor. Its bounds are plain arrays, which `combine_shade` only
reads (`DIMENSION(:), INTENT(IN)`). A grep asserts that nothing maps a point into the log box any more.

### Block 1at — Anytime record (login, fast, no CORE binary)
The record of every new best a rank evaluates, made at the moment the objective returns it (internal note 2026-10-20-anytime-trace-design, `src/output/anytime.c`). `test_anytime.c` drives the
recorder through a scripted sequence with an injected clock and checks every row exactly: the first finite cost
and every strict improvement make a row, a tie or a worse value does not; NaN, both infinities and `+-DBL_MAX`
never do; an evaluation made with residuals, a Jacobian, a Hessian or a gradient requested is counted and makes no
row; a count-only evaluation (NL2SOL's probe) is counted. The origin is
`initTIME` as it is when the row is made (the MPI methods' `saveinittime_`), or the instant the sequential methods
register with `hpcopt_anytime_clock_start_`. The text file `anytime_id<N>.csv` holds the header and the rows byte
for byte; a new run starts empty and rewrites it; a constrained problem records nothing and writes nothing; no
file without `test.output`, and none for a rank that makes no row; `HPCOPT_ANYTIME_ALL=1` writes one line per
counted evaluation to `anytime_all_id<N>.csv`; four threads evaluating 20000 points each give a strictly
decreasing fx, non-decreasing time and n_eval, and the minimum over all of them last. Through the two evaluation
entry points of `evaluationinterface.c`, linked as shipped: an evaluation is counted and recorded, a failed one
counted only, and a point the run-time guard refuses neither. Source assertions pin the hook sites per function
-- every objective call of `evaluationinterface.c` and `localsolvers.c` the method counts is followed by the
record in the same function, `ls_check_residual_convention` (never counted by the method) by none, and
`fides_eval_cb` by one, its evaluation (a callback the guard refused is not counted, block 1fs) -- and require the
statement after `SYSTEM_CLOCK(count=clock_start)` in `scattersearch.f90`
and `shade.f90` to be the clock registration, and `main_file.c` to open and close the record in both run loops.
`test_system_clock` (`test_system_clock.f90` with `test_system_clock_main.c`) pins the clock those two methods
time themselves with: gfortran's `SYSTEM_CLOCK` with 8-byte integers is `CLOCK_MONOTONIC` in nanoseconds -- the
record's clock -- and with default integers the same clock in milliseconds folded at 2^31, which wraps every 24.86
days of the node's uptime and made a run that straddled the wrap time itself backwards; the block requires
`scattersearch.f90` and `shade.f90` to declare `clock_rate`, `clock_start` and `clock_stop` `INTEGER(KIND=8)`.
A rerun into the same directory starts without the previous run's `anytime_id<N>.csv` and `anytime_all_id<N>.csv`
(`begin_run` removes them when the run writes files; another rank's file, and a run without files, are left
alone). A row the arrays could not take (`hpcopt_anytime_debug_fail_alloc`) reaches the text file only and leaves
the record not whole (`hpcopt_anytime_complete`); the block asserts that both run loops of `main_file.c` reduce
that flag over the ranks and hand it to the drop, and `test_drop.c` (block 1y, case D) that the drop then keeps
the text files.
The file, the HDF5 group and the JSON key of real runs are held by blocks 1om, 1w and 1x. The integration runs of
the record (real methods on AMIGO and BBOB, a SLURM job) are judged by `validation/check_anytime.py`: the shape of
every worker's record, its times within `[0, totaltime]`, its best against `/global/fx`, the text files against the
merged record, the method's convergence curve never ahead of the record, the counts against `/global/n_eval`, and
with `HPCOPT_ANYTIME_ALL=1` the record as exactly the running minimum of the evaluations (so the record's minimum
over `time <= T` is the best evaluation made by `T`); `--killed` checks what a SIGKILLed run left.
`test_check_anytime.py` holds that checker to run directories written by hand, the right one and one for each way of
being wrong, and requires each to fail on exactly the check it breaks.

### Block 1np — HPCOPT_SHADE_NP0 (login, fast, no CORE binary)
The experimental override of eLSHADE+'s initial population (`src/method_module/shade_np0.c`): shade starts from
`18*nvar` individuals and that is not an input field on purpose; `HPCOPT_SHADE_NP0=<n>` replaces it for
experiments. `test_shade_np0.c` (the shipped `shade_np0.c` alone): the parser takes a decimal integer from 4 (the
size LPSR shrinks to) to 1e9 and nothing else -- no sign, space, fraction, exponent or overflow; for shade the
setup read applies a valid value (read once: a later change of the environment does nothing) and refuses an
invalid one with ERROR[68] and exit code 68, in a child, naming the value; for another method a set value is one
`WARNING:` line on rank 0 and no effect, an invalid one included; unset, the query says "no override" and the
merged results get no `shade_np0`. Source assertions: `shade.f90` asks once and keeps its `18*nvar` line for the
unset case, COSHADE never asks, the setup reads the variable once, and the logfile line comes after
`initprintfile`.

### Block 1nl — NL2SOL and a point that cannot be evaluated (login, fast, no CORE binary)
NL2SOL (`nl2sol.dn2gb`, `nl2sol.dn2fb`) evaluates through `calcr_` and `calcj_` (`localsolvers.c`) by reverse
communication, and its contract for "R, or J, cannot be computed at X" is `NF = 0`: `dn2gb.f` and `dn2fb.f` turn it
into `IV(TOOBIG)` and try a shorter step from the last accepted point. When AMIGO's integration fails at a trial
point, `calcramigo_` hands back DBL_MAX in every residual of the failed experiment; passed on as a value, that vector
made every later iterate NaN (measurement V, 2026-10-21: B4, eSS + `nl2sol.dn2gb`, 1098 of 1147 residual calls of one
search on NaN points, ERROR[60] on `x[0] = -nan` with `HPCOPT_CHECK_BOX=1`). `test_nl2sol_nf.c` drives the two
functions, extracted verbatim, with a scripted objective: an evaluable residual vector leaves `NF` alone, is handed
on as it came and becomes the best point; a vector of DBL_MAX, or one with a NaN, is `NF = 0` and not the best point;
the next evaluable one is a value again; an evaluable Jacobian leaves `NF` alone, and one with a NaN, DBL_MAX or
infinite cell is `NF = 0`. And the last Jacobian of a run: a Jacobian of 0.5 s, cheap residuals until 0.3 s of a
2-s `<maxtime>` is left -- more than the guard's reserve, less than a Jacobian -- and `calcj_` starts no other one
(it stops NL2SOL without calling the objective), the run still inside its `<maxtime>`; a new run has timed none and
makes its first. And the best points `calcr_` keeps (2026-10-23): by ||R||^2, exactly as before (what a search the
budget cuts midway returns), and next to it by the cost, which `NL2SOL_pe` returns instead, whatever ended the search,
where the class's convention is found broken in a one-process run (`ls_gn_offset_broken`, PEtab_PL_v4_0_0's
estimated noise parameters with the deployed glue) -- the point with the larger ||R||^2 and the lower cost, and never
a cost that is not a number. And the verdict at nl2sol's own evaluations: where the residual-mode value is the cost
(HALF_SSQ, NORM; `s_ls_sample_conv`) `calcr_` samples the convention at every evaluation, so a HALF_SSQ offset that
moves breaks it at the search's second evaluation; a constant offset at five points does not, and leaves the verdict
open -- only start-point samples close it (`ls_gn_offset_probe`: the points of one search are too close to tell a
constant from a term of x), so five nearby points with one offset and then a far one with another break it; a VEP
cost that is sum(r^2), not ||R||, breaks NORM; with no class to sample nothing is decided. And a trial point that is not finite
(2026-11-13, finding A of the NIST verification: NL2SOL's step from a Jacobian whose columns hold subnormals is NaN in
every coordinate): `calcr_` stops NL2SOL without evaluating or counting it, the residual array and the best point are
left as they were, an infinite coordinate is no point either, `calcj_` takes no Jacobian at one, and a finite point is
evaluated as before.

### Block 1fs — fides search: the count and the callback (login, fast, no CORE binary)
`callfides_` and `fides_eval_cb` (`localsolvers.c`), extracted verbatim with the two helpers they call
(`ls_bound_check`, `ls_check_residual_convention`), driven by a scripted `fidescpp_minimize` that makes the callbacks a
search makes; the guard, the evaluation entry, the anytime record, the Gauss-Newton convention and BLAS are linked as
shipped (`test_fides_cb.c`). The objective is a residual model with its analytic Jacobian, turned into the cost and
gradient of each class's convention. **The count**: a search whose guard refuses part of its callbacks adds to the
run's count -- and to the anytime record's -- the evaluations it made and nothing else; until 2026-10-21 it added
fides' count of callbacks, refusals included (measurement T's finding: `/global/n_eval` held points nobody evaluated).
**The answers** (`fides_wrap.hpp`): a point the objective could not evaluate -- DBL_MAX, NaN, either infinity, no
gradient, no Jacobian in Gauss-Newton mode -- reaches fides as `+inf`, a refusal of the guard as DBL_MAX with zero
derivatives and no objective call. **fides itself** (`test_fides_wrap.cpp`: the shipped `fides_wrap.cpp` against the
vendored `libfides.a`, a convex quadratic in a box, BFGS and Gauss-Newton): a trial point that cannot be evaluated
(NaN or infinite value, NaN gradient or Hessian) is a rejected step and the search goes on to the minimum -- until
2026-10-21 the wrapper handed fides DBL_MAX with a zero gradient for it and fides stopped there on gtol, "gradient
norm 0.00E+00 < 1.00E-06", at the start point; a start point that cannot be evaluated, or the caller's stop there,
is -6 after one callback with x as it came; the caller's stop later ends the search on that callback at the best
point found. **The cost first**: at every trial point the wrapper asks for the cost alone (`g == NULL`), and for
the derivatives only right after it, at the same point, when the cost is below fides' current value -- a trial
point whose cost is not below it, or cannot be evaluated, never has its derivatives asked for (on AMIGO B2 that
evaluation took 1208 s at a point whose cost alone failed in 0.10 s); the callback evaluates the cost alone in the
global phase's mode, recorded by the anytime record, with callfides_' mode put back after it; and a trial point
whose cost improved but whose derivatives failed is the search's result. **A cost that is not below the current one
is never a step**, whatever fides predicted for it: its subproblem can predict an increase when the Hessian is not
positive definite, and its ratio then accepts one. Gauss-Newton with a Hessian that has a negative eigenvalue (a
4-variable problem an xorshift search found, `S1/build/probe/probe_pos2.cpp` k = 135), with fides' own iteration
table captured from its logger: fides predicts an increase, no accepted step raises the cost, and the search ends on
its own tests (49 iterations, ftol) -- the wrapper used to answer such a point with the current point's
derivatives, which walked this search uphill 159 times to max_iter and, in BFGS, made the update take y = 0 and end
`not_finite` (all 4 BFGS runs on PLANG 3.1.0). **The box**: over 600 deterministic boxed
quadratics (n = 6, both modes) every point the callback gets and every result lies in `[lb, ub]` -- fides' own
trial points can be a rounding outside (2 of 12153 before 2026-10-21, and an iterate 1 ulp above log 2 ended a VEP P1
log-variant run with ERROR[60]); fides' own `exceeded_boundary` end stays in at most 1 % of the searches. **The
tolerances**: the quadratic times 1e-6 converges as far as the unscaled one; and a cost of exactly 0 everywhere
with a gradient that is not 0 (a VEP ||R|| held at its data) ends on ftol at the first rejected step, at the start
point -- with fatol 0 the test `|f - f_prev| < frtol |f_prev|` never passes at f_prev = 0 and the search rejected 26
steps until its radius was too small; fatol is DBL_MIN since 2026-10-23, which moves nothing above |f| ~ 3e-284.
**The convention check**
(`ls_check_residual_convention`, at the start points of fides.gn and nl2sol searches until `LS_GN_OFFSET_SAMPLES` = 3
samples are taken, each case in a child): it warns for an AMIGO cost that is not sum(r^2) (a model on llk) and a VEP cost that
is not ||R||, and not for a NIST SSR, a VEP ||R|| or a PEtab 0.5 sum(r^2) + const -- it used to warn on every VEP and
PEtab run. Since 2026-10-23 (**offsets**, four searches from four points) it also warns for a PEtab cost whose offset
`cost - 0.5 sum(r^2)` changes with x (the 0.5 sum(log(2 pi sigma^2)) of estimated noise parameters, PEtab_PL_v4_0_0;
HALF_SSQ was never compared), and for an AMIGO model on llk as the AMIGO wrapper answers it -- sum(r^2) as the value
whenever residuals are asked for, so the cost is now asked for alone; it makes two evaluations per sample and none
after the third, and `ls_gn_offset_broken()` keeps the verdict. Its tries are capped, not only its samples
(`LS_GN_OFFSET_TRIES`): eight searches from points that give no sample -- no residuals, or the first sample's point
again -- make 4 x `LS_GN_OFFSET_SAMPLES` evaluations, where every search used to pay two. **The chain rule** (`<log_search>` 1, fides and fides.gn): on a box with each kind of log variable
(`lb > 0`, `lb < 0` with its shift, `lb = 0`), the objective is handed E(y), the value is the cost there, the
gradient is d f / d y and the Gauss-Newton Hessian is the class's (2 J^TJ for AMIGO and NIST, J^TJ for PEtab,
(J^TJ - gg^T)/||R|| for VEP) of J_y = J_x diag(dx/dy), all against central differences in y of f(E(y)) and r(E(y));
in the natural variant the gradient is the objective's bit for bit.

### Block 1fv — Vendored fidesc (login, ~20 s, compiles with both GNU toolchains; the CORE binary for part C)
fidesc, the C11 translation of fides 0.8.2, is compiled into CORE from `src/fidesc`, the copy `tools/vendor_fidesc.sh`
made from a clean fidesc checkout (`src/fidesc/VENDORED.md`: the fidesc commit and an md5 per file). **A. The copy is
the copy**: `tools/vendor_fidesc.sh --check` -- the directory holds exactly the script's list, VENDORED.md names the
commit, every file and `validation/fidesc_linked_ref.json` still has its md5, so nothing was edited by hand -- with two
negative cases on a scratch copy (`VENDOR_FIDESC_ROOT`): a file edited by hand and a file missing are both refused;
and the Makefile's `FIDESC_SRC` is the script's list of `.c` files (`cmake_source_parity.sh` holds CMake's list to the
Makefile's). **B. The flags**: every fidesc source compiled, into a scratch directory, with the line the Makefile
itself prints for its object (`make -n -B`, `TCSTAMP=/dev/null`), gnu-mpi and gnu-seq: `-O3 -DFX_BLAS_LINKED` on each
and on no other object (`ls_gn.o` is the control), `-fvisibility=hidden` on `brentq.o`; no compiler diagnostic; zero
fused multiply-add instructions (fidesc's own fpcheck, objdump's exit status read); `brentq` GLOBAL HIDDEN, every
other global `fx_*`/`fides_*`, `fides_minimize` defined once, by `optimizer.o`. The GNU toolchains compile for
`-march=x86-64`, which has no FMA, and `-std=gnu11` allows contraction, so a later `-march` would silently fuse
`a*b+c` -- this is the check that would see it. **C. The binary** (`$HPCOPT_BIN`, else `bin/paralleltestbed_CORE`,
else the gnu-seq one; SKIP without one): exactly one exported `fides_minimize` -- fidesc's, since the fides-cpp
wrapper's functions are `fidescpp_minimize`/`fidescpp_status_str` (renamed 2026-12: two definitions in one link are a
duplicate symbol, and CORE is linked `--export-dynamic`) -- both `fidescpp_` functions, fidesc's `fx_` functions, no
`fides_status_str` and no `brentq`. ctest: `suite_1fv` (quick).

### Block 1fc — fidesc search: callfidesc_ on the vendored fidesc (login, fast, no CORE binary)
`callfidesc_` and its callback (the fidesc adapter region of `localsolvers.c`), extracted verbatim with the
`FIDES_*` codes, the `gn_shared` region (`ls_gn_hessian_assemble`, `fides_gradient_to_method`) and the two helpers
they call (`ls_bound_check`, `ls_check_residual_convention`), linked against the vendored fidesc (`src/fidesc`,
compiled with `-O3 -DFX_BLAS_LINKED`), the real `nist_bench.c` and the NIST objects of block 5
(`test_fidesc_cb.c`). **The codes** (the adapter's error table): no time left before the start is -7 with nothing
evaluated and x0, F0 and the count as they came; a box fidesc refuses (lb > ub, NaN) is -100 with
`status=ValueError` on the line; an x0 beyond fidesc's bound margin is -4 before any evaluation; an x0 the
objective cannot evaluate is -6 after one; a guard refusal at x0 is -7 with no evaluation; a guard refusal or the
evaluation cap later is -7 at the best point (the cap also alone, with the guard off); a convergence is 1-3; a fidesc error after its setup (its Newton
root finder forced to fail, `fx_test_hook_set`) is -100 at the best point. **The callback**: x0 is one full
evaluation; every later point is evaluated cost first -- the cost alone in the global phase's mode, recorded,
with the search's mode put back -- and with its derivatives only when that cost is below the accepted value; a
refusal is not counted; a trial point that cannot be evaluated is a rejected step and the search goes on.
**The monitor** keeps the accepted value, stops on a refusal or on the cap, and asks no `ls_budget_` function
(also pinned in the source). **The chain rule** (`<log_search>` 1): the gradient and the Gauss-Newton matrix of
each convention against central differences in y; the matrix is symmetric bit for bit. **Cost first changes no
iterate**: on Rosenbrock, the decay model and the 27 NIST problems from both start points, BFGS and Gauss-Newton,
a search with the cost-first callback and one with full evaluation take the same iterates (value, radius, point)
bit for bit, and `callfidesc_` returns the same point.

### Block 1i — fides.gn and fidesc.gn: the input guard, and the dispatch of fidesc (login, needs the CORE binary and mpirun, ~1 min)
`fides.gn` and `fidesc.gn` build a scaled J^T J, so a class without residuals is refused at the input with ERROR[47]
(`input_module.c`; each case runs one rank, so an accepted configuration stops at ERROR[39] after the whole parse):
noiselessBBOB + fides.gn and + fidesc.gn are refused, the second naming fidesc.gn and pointing at `fidesc`;
systemBiology_AMIGO + fides.gn and + fidesc.gn, and noiselessBBOB + fides and + fidesc, are accepted. Then the other
half of a solver name, its branch in `localsolver.f90` (a whitelisted name without one ends the run with STOP 13):
one run per name on NIST chwirut1 (`inputs/nist/nist_02_chwirut1.xml` with `<solver>` fidesc or fidesc.gn and a
600-evaluation budget; saCeSS on 2 ranks, ScatterSearch on one when the binary is a sequential build) ends rc 0 with
at least one `fidesc gn=0 exit=` / `fidesc gn=1 exit=` line of `callfidesc_` and no "local solver not dispatched".
`OPENBLAS_NUM_THREADS=1`.

### Block 1fl — fidesc on the system OpenBLAS (login, about 1 min, no CORE binary)
fidesc is bit-exact against Python
fides 0.8.2 only in its own build, which dlopens numpy's and scipy's OpenBLAS copies. Inside CORE it is compiled
with lib's GNU flags plus `-O3 -DFX_BLAS_LINKED -I./src/fidesc` and linked to the system OpenBLAS 0.3.12
(`libopenblas_haswellp-r0.3.12.so`, OpenMP build). The block compiles the vendored `src/fidesc/*.c` with exactly
those flags (and fails when the Makefile stops giving them), links `test_fidesc_linked.c` and lib's NIST C seam
to `-lopenblas`, and runs fidesc's reference problems from `fidesc_linked_ref.json` (the fixtures of fidesc's
linked-check, copied by `tools/vendor_fidesc.sh`; `fidesc_linked_ref.py` checks the schema and flattens them):
Rosenbrock (and Fletcher, if a fixture names it) rebuilt from fidesc's `problems/fidesprob.c`, NIST models through
`nist_c_ssr_residuals_jacobian`, default options, the fixture's function kind and update scheme. Final f and x
must agree with the bit-exact build's: `|df| <= 1e-8 max(1,|f|)`, `max|dx| <= 1e-4 max(1,max|x|)`, and the
backend must answer `"linked"` with thread count -1. Negative control: every reference f moved by
1e-6 max(1,|f|) must fail every problem. `OPENBLAS_NUM_THREADS=1` (dsyevr, dgesdd and dgelsd change bits with
the thread count).

### Block 1ng — the gradient NLopt solvers (login, fast, no CORE binary)
`nlopt.LBFGS` and `nlopt.VAR1` run through `callnlopt_` and `fitnessfunction_nlopt` (`localsolvers.c`).
`test_nlopt_wrap.c` drives the two, extracted verbatim with the statics `ls_bound_check` and `nlopt_box_unscale` they call
and the path `callnlopt_` hands the derivative-free three to (the `ls_box` and `nlopt_dfo` blocks, with `hpcopt_seed_for`
and c-cmaes' boundary transformation; block 1nd drives it), against the
vendored NLopt with scripted objectives; E and the box check, the budget guard, the sampling space and the anytime
record are linked as shipped. With `<log_search>` 1 NLopt steps in the method's coordinates y: the objective must be
handed E(y) and NLopt `d f / d y`, the benchmark's gradient times `dx/dy` (`exp(y)` for a LOG variable) -- held to a
central difference of `y -> f(E(y))` on a box with a LOG, a shifted LOG and a LINEAR variable; LBFGS and VAR1 then
reach the natural optimum on the method's box with every point the objective is handed in `[lb, ub]`. The natural
variant passes NLopt's x and the benchmark's gradient through bit for bit. And the two have no absolute stopping
tolerance: NIST lanczos1's model (three exponentials) on exact data, whose sum of squares goes to 0, from NIST's start1
on NIST's box, ends below 1e-12 -- with `|delta f| < 1e-12` as a stop LBFGS ended at 1.4e-7 and VAR1 at 8.8e-12, still
descending, as on NIST lanczos1-3 from both official start points. And the guard before every evaluation: NLopt reads
its evaluation count and its clock only between iterations, and a luksan line search makes up to ten evaluations
without looking; with every trial point rejected (no gradient there) the two made 12 evaluations on a cap of 6 and
ran 4.8 s on a `<maxtime>` of 4 s at 0.4 s per evaluation. Now they stop at the cap and inside `<maxtime>` (the
reserve of `ls_budget_stop`), hand back the start point, and count no refused callback as an evaluation. Last, the
relative x test in each range's units: two sensitive parameters of scale 1e-3 next to one of 3e7 the cost does not
depend on -- the shape of AMIGO B2, parameters from 1e-6 to 5.6e7 -- must converge; with NLopt's unweighted
`sum |dx_i| < xtol_rel sum |x_i|` they stopped on XTOL after 4 evaluations, 12 % off. And the search in the box's
units: NIST's misra1a (`b1 (1 - exp(-b2 x))`, b1 ~ 239, b2 ~ 5.5e-4; data, box and start points as
`benchmarks/nist/src/nist_data.hpp` stores them) must reach its certified sum of squares, to the NIST family's VTR
(1e-9), from both of NIST's start points. Searching x itself the two stopped at 19.5 from start 1 (FTOL, 26
evaluations) and at 0.137 / 0.278 from start 2 (certified 0.12455); iterating `z = x / (ub - lb)`
(`nlopt_box_unscale`, extracted with the other three) they reach it. The budget case above also holds the map to
handing back the start point bit for bit. And points that are not points, on the callback itself: an iterate with a
NaN in it is not handed to the objective (refused, as on a spent budget; the box clamps compare, and a NaN passes
every comparison; the box check stops it, but only with `HPCOPT_CHECK_BOX=1`), and a NaN gradient
component or an infinite cost make the point not evaluable, DBL_MAX with a zero gradient and counted as `nonfinite`
(before: the objective was called with the NaN, the NaN gradient went through with the finite cost, and the
infinite cost went out as DBL_MAX with the benchmark's gradient). A search on `100 sum (x_i - 2)^2` whose gradient
is NaN wherever the cost exceeds 1000 ends at a finite point of the box with no non-finite point handed to the
objective -- a characterisation: luksan never took the NaN step on it before the change either.

### Block 1mq — MISQP's own I/O (login, fast, no CORE binary)
`lib/misqp/gnu/libmisqp.so` (GCC 4.4.7, no source) cannot do Fortran I/O against this libgfortran: every I/O
statement inside it ends the process with exit code 2 (internal note 2026-09-12-misqp, section 1). `iprint` 0
keeps misqp.f quiet, but its QP solver QL prints its error messages regardless, and on NIST hahn1 (both start
points) and kirby2 one misqp local search ended the whole run. `misqp_io_guard.c`, called by `RUN_MISQP` before its
first MISQP call, points the library's own GOT slots of the eight libgfortran I/O entry points it imports at no-ops.
`test_misqp_io_guard.c` calls QL directly with a working array too short and `iprint` 1: in a child without the guard
the process dies with exit code 2 -- the defect, on the shipped library; in a child with it QL returns its failure
code (IFAIL 5), the dropped statement is counted, all eight slots are rewritten, the warning is printed once however
often it is asked for, and the program's own Fortran I/O (`test_misqp_io_own.f90`) still prints. A source assertion
holds `RUN_MISQP` to installing the guard before `CALL MISQP`.

### Block 1zv — Variables at and below zero (login, fast, no CORE binary)
The natural variant (`<log_search>` 0) searches `[lb, ub]` itself, so a variable can sit at 0, next to it or below
it; the negative-variable review of 2026-10-23 found
code that assumed it could not. **B6's Jacobian** (`test_b6_jacobian_alias.c`): `b6_get_jacobian` (ggn.c, in
libAMIGObench.so) evaluates through `ggn()`, which truncates the array it is handed in place to a grid of 1e-5, and
it was handed the caller's point -- in the natural variant NL2SOL's own iterate -- so every Jacobian floored the
search's point (66.9 % of the campaign's natural dn2gb searches on B6 ended worse than they started, none in the log
variant). `amigo_dl_jacobian` hands it a copy. The test compiles `benchmark_amigo_dl.c` and `ls_budget.c` as the
CORE binary does, loads the library a run loads (`HPCOPT_AMIGO_SO`, else the in-tree link) and, at a B6 point off
the grid with coordinates next to 0 of both signs, holds `amigo_dl_jacobian` and the evaluator in calcj_'s Jacobian
mode (also fides.gn's) and in the gradient mode (fides; the fides variants evaluate a copy of their iterate and
returned the floored copy only from a search that never improved on its start; nlopt.LBFGS / VAR1 evaluate a
scratch point rebuilt at every call and were never affected) to leaving the point bit for bit, the Jacobian to the
one a private copy gets, and the cost at the point the gradient-mode evaluator leaves to the cost at the point it
was handed. On the base it fails four checks (36 of 37 coordinates moved).
**ssm_isdif2** (`test_ssm_isdif2.f90`), the test `ssm_local_filters` keeps a local solution by (new only if it
differs from every stored one): `typesearch` was set to "LT" once, before the loop over the stored solutions, and
turned to "GE" inside it, so from the second stored solution on the eps test read `denom >= eps` and MATLAB's
relative 1 % test became an absolute one. The real subroutine, extracted verbatim with the real `find_in_vector`,
gets the solution that matters as column 1 and as column 2 of the store: a relative 1e-3 match at ~1e3 is the same,
a relative 50 % difference at ~1e-4 is different, 0 against 1e-20 is the same, in either column, and a point stored
twice counts 2. On the base the four column-2 checks fail.
**eSS's duplicate test** (`test_duplicate_floor.f90`): `check_duplicated_replace` calls two reference-set members
duplicates when every coordinate passes `|a - b| / max(|a|, |b|) < 1e-3`, which no pair passes next to a
coordinate's 0 (+1e-9 against -1e-9 is a ratio of 2). The denominator is floored at 1e-3 of the method's box width
where the box holds 0 (`XL <= 0 <= XU`) and is at most 1e10 wide; a box away from 0 (`XL > 0` or `XU < 0`) keeps the
old test, which never degenerates there. The pair test is cut verbatim out of the subroutine (from
`ALLOCATE(denom22` to `CALL reajust_index(BBB)`) and run with its own names on the real `common_functions.f90`:
+1e-9/-1e-9 and 0/1e-12 in [-2, 2] and the log variant's ln x next to x = 1 are duplicates; 0.01/-0.01 in [-2, 2] is
not; in [10, 30] and [1e-5, 1e3] (`XL > 0`), in [-2, -1e-3] (`XU < 0`) and in a [-1e24, 2] sentinel box the
denominator is `max(|a|, |b|)` bit for bit, and 1e-4/1.05e-4 in [1e-5, 1e3] and -1e-3/-1.0015e-3 in [-2, -1e-3] are
not duplicates (an unguarded floor would merge both). On the base the first three fail; with the floor applied
wherever `XL <= 0` (the first version of this fix, 18b1e31) the [-2, -1e-3] case fails, and with no sign guard at
all the [1e-5, 1e3] case fails too.
**nl2sol.dn2fb's difference step** (`test_dn2fb_tiny_box.c`): dn2fb.f differences x_k with
`H = sqrt(eps) max(|x_k|, 1/D_k)`; next to 0 the scale term sets it, and in a box like [0, 1e-7] it can outgrow the
room on both sides: TOOBIG, IV(1) = 65, the end of the local search. Such a step is half the box's width now; one
that fits on either side is left alone. (B3's deterministic runs end one dn2fb search each with IV(1) = 65 by the
other way to TOOBIG -- a residual that cannot be evaluated at the difference point, the step shrunk below HLIM --
which this does not change.) The library's NL2SOL (the sub-Makefile's SRC list, compiled with its flags, ~20 s) with
NL2SOL_pe's settings on a toy problem with one variable in a tiny box, against the base computed in the block: a
second NL2SOL whose dn2fb.f is the shipped one with the fix's two statements taken out by sed (a dn2fb.f without them
is its own base), built by the same compiler with the same flags, whose results the test reads (`--print`). In
[0, 1e-7], in the natural chart with a weak dependence (s = 1e-2, 1e-4), the base ends with IV(1) = 65 from three
start points (checked, so the reference is the unfixed code) and the search now converges to the solution, asking
for no residual outside the box; every case whose step always fitted (natural chart, s = 1e2, 1; the log chart)
ends as on the base, IV(1), iterations, calls and point bit for bit; and in [0, 2.5e-8] from either bound, where the
first step of x2 is wider than half the box and fits on one side (checked), the search ends as on the base, bit for
bit (a clamp applied to every step wider than half the box fails these four).
**misqp's difference step** (`test_misqp_step_zero.f90`): both gradient helpers of misqp_interface.f90 step by
`1e-7 max(1e-5, |x|)`, 1e-12 at x = 0, where the objective's own noise is the derivative. Where the box holds 0
(`XL <= 0 <= XU`) and has a width W in (0, 1e10] the scale is `max(1e-5, |x|, 1e-2 W)`. The real helpers, extracted
verbatim as block 1c extracts them, serial and OpenMP, on test_misqp_stubs.c's linear objective: at x1 = 0 the step
is 4e-9 in [-2, 2] and 1e-9 in [0, 1] (1e-12 on the base) and df(1) is the derivative to 1e-6; x2 = 0.5 in [0.1, 1]
and x2 = 1e-3 in [1e-5, 1e3] (`XL > 0`), x1 = -5e-3 in [-2, -1e-3] (`XU < 0`) and x1 = 0 in a [-1e24, 2] sentinel box
keep the old step bit for bit. On the base the six x1 = 0 checks fail; with the floor applied wherever `XL <= 0` (the
first version of this fix, 18b1e31) the two [-2, -1e-3] checks fail, and with no sign guard at all the two
[1e-5, 1e3] checks too.

### Block 1cm — CMA-ES as a local search (login, fast, no CORE binary)
`test_cmaes_ls.c` drives `callcmaes_`, extracted verbatim with the rest of the CMA-ES section of `localsolvers.c`
(from the `cmaes_initial_sigma` block to the end of `callcmaes_`), the `ls_box` block, `ls_bound_check` and
`hpcopt_seed_for`, linked
with c-cmaes, the evaluation entry, the budget guard and the anytime record as shipped, on a scripted objective and
with `HPCOPT_CHECK_BOX=1`. **box**: widths from 1e-6 to 1e6 and the sphere in box units -- c-cmaes used to stop
every such search at generation 0 on its condition-number test (maximal condition 9.01e12; AMIGO B2's widths give
2.9e23, measurement T 2026-10-20), one evaluation long; the search must now run, reach 1e-4 of the start's cost, stay
within `<evalmax>`, report the calls it made and hand back the cost of the point it hands back. **fixed**: a
coordinate with `lb == ub` (the boundary transformation used to end the process) keeps its value while the others
are searched, in a child process. **never worse**: from the optimum the search hands the optimum back. **files**:
the test runs in an empty working directory and must leave it empty -- c-cmaes appended its parameters to
`./actparcmaes.par` at every `cmaes_init` and its warnings to `./errcmaes.err`, ending the process when that file
could not be opened; its messages now go to stderr. **clock**: 25 ms evaluations, 0.15 s of `<maxtime>` left -- the
budget guard was asked once per generation and the search finished the generation it had begun (0.10 s, four
evaluations, past `<maxtime>` here); it must end within one evaluation of it. **repeat**: the same seeded search in
three child processes must be the same search bit for bit -- c-cmaes skipped eigendecompositions once they had taken
20 % of the CPU time, so on a cheap objective the search depended on the machine's timing (889, 937, 937 evaluations).
**tiny**: the **box** search on the sphere times 1e-14 -- c-cmaes' TolFun and TolFunHist (1e-11 and 1e-12) are
absolute, the range of such a cost is below them at the first generation and the search stopped there, 9 calls long
(on NIST lanczos2 at f = 1.9e-8 for a certified 2.2e-11); both are now relative to the best cost below 1, and the
search must run past its first generation and reach 1e-4 of the start's cost. **log**: with `<log_search> 1` the
search runs in the sampling space, in a child process with `HPCOPT_CHECK_BOX=1`, and every point the objective gets
is natural (the log variant refused cmaes with ERROR[67]). **boundchk**: `HPCOPT_BOUNDCHK=1` (`ls_bound_check`, the
diagnostic `callcmaes_` and `callnlopt_` run on the start point they are handed) reports a start point with a NaN
coordinate as outside the box -- its test was `x0 < XL || x0 > XU`, which a NaN passes; `hpcopt_check_box`'s is
`!(lb <= x <= ub)`, which does not let one through.

### Block 1nd — NLopt derivative-free local searches (login, fast, no CORE binary)
`test_nlopt_dfo.c` drives `callnlopt_` for `nlopt.SBPLX`, `nlopt.BOBYQA` and `nlopt.PRAXIS`, extracted verbatim with
what it calls in `localsolvers.c` (`fitnessfunction_nlopt`, the `ls_box` and `nlopt_dfo` blocks, `ls_bound_check`,
`nlopt_box_unscale`) and
`hpcopt_seed_for`, linked with the vendored NLopt 2.7.1, c-cmaes' boundary transformation, the evaluation entry, the
budget guard and the anytime record as shipped, on a scripted objective that counts what it is given. Each case was
first measured on the 27 NIST StRD problems from their two official start points (S2, 2026-10-21). **count**: the
evaluations reported are the objective calls made and `<evalmax>` bounds them -- PRAXIS reported
`nlopt_get_numevals`, which counts trials NLopt refuses at the bounds without calling the objective and misses the
evaluation after each random step (42 of 54 NIST searches; here 489 reported for 220 calls). **never worse**: from the
optimum each search hands the optimum back. **box**: on ten boxes whose optimum is outside them no point outside
`[lb, ub]` reaches the objective -- BOBYQA's rescaling left the box by an ulp (3 of 54 NIST searches ended on
ERROR[60]; here 34 points). **nan**: no NaN point reaches the objective -- PRAXIS's line search made NaN iterates of
NLopt's HUGE_VAL for a trial outside the box, and NLopt's bound test lets a NaN through (10 of 54 NIST searches ended
on ERROR[60] with `x = nan`). **failed**: next to a region where the objective is NaN the search goes on to within 0.1
of the best evaluable value -- the DBL_MAX it was handed overflowed BOBYQA's quadratic model (stopped at 0.172 after
38 calls). **edge**: PRAXIS from a start by the bounds reaches the optimum on them (it stopped at 0.286 against
0.27 while NLopt refused its trials outside the box; it now searches R^m through c-cmaes' boundary transformation).
**scale**: each solver on a box whose widths span twelve orders of magnitude -- NLopt gave PRAXIS one step, the
smallest of the per-coordinate defaults (0.74 to 0.555); the searches now step in box units (`ls_box`, shared with
`callcmaes_`). **repeat** (run first, before any search lets NLopt seed its generator from the clock): the same
seeded PRAXIS search in three child processes gives the same search and leaves NLopt's generator in the same state
-- PRAXIS's random steps came from the clock-seeded generator (814, 1500, 973 evaluations). **tiny**: the sphere of
**scale** times 1e-14 -- NLopt's absolute ftol of 1e-12 ended every search at its first iteration (PRAXIS stopped on
NIST lanczos2 at f = 2.5e-9 for a certified 2.2e-11, result FTOL_REACHED); only the relative tolerances are left, and
each solver must reach 1e-6 of the start's cost. **nearbound**: BOBYQA, on the square of the sphere (a quartic: on the
sphere itself BOBYQA's first model step lands on the optimum), from a start 8.9e-16 below the upper bound of one
coordinate (not the first) -- NLopt divides the absolute xtol by that coordinate's step ratio to get BOBYQA's final
trust radius, which came out above the first one, and BOBYQA returned after its 2n+1 initial interpolation points
(both PLANG 4.0.0 searches in natural coordinates, 591 evaluations); it must go on and reach 1e-6 of the start's
cost. **log**: with `<log_search> 1` each solver searches the sampling
space, in a child process with `HPCOPT_CHECK_BOX=1`, and every point the objective gets is natural (the log variant
refused the three with ERROR[67]).

### Layer 1c — eSS core units (login, fast, no CORE binary)
Fortran tests compiled against the real module sources.

- `test_qsort_ind.f90`, built with **`-fcheck=bounds`** because that is what
  turns the defect into a failure instead of silent corruption: `QsortC_ind`
  took its two-element branch for any size not greater than 2, so a one-element
  array read `A(2)` and, on one path, wrote `A(2)` and `ind(2)` as well. Before
  the fix the test aborts with *Index '2' of dimension 1 of array 'a' above
  upper bound of 1*; after it, six checks pass, the size-2 ones confirming the
  branch that worked still does.
- `test_finish_xbest.f90` exercises the assignment the `<finish>` refinement
  used to make. `outfuction%value` is the scalar cost and `%x` is the vector, so
  `xbest = outfunct%value` broadcast the cost over every component: a correct f
  beside a solution of dim copies of that f, which in sacess is then sent to the
  other processes. Reaching that branch from a real run needs the final
  refinement to strictly improve on an already locally-refined best, which three
  attempts on BBOB did not produce, so the assignment is tested directly.
- `test_shade_ls_point.f90` (the real `ssm_local_filters`, extracted verbatim)
  also holds the cap of a local search to the evaluation budget left, in saCeSS
  and COSHADE: `ls_budget_search_cap` on its own (the share
  `ceil((E - view) / W)`, the skip when nothing is left or the share is below
  the solver's floor, a cap of 0 left alone, budgets past the default INTEGER),
  then the routine with the stubs of `test_nlc_stubs.c`. With the count
  exchange off -- every other method, every sequential run -- the search runs
  with its `<evalmax>` whatever the budget says, no floor applies, and no view
  is asked. Armed, the local solver is handed the cap (50 of 100 with 50 left,
  25 with 100 left over 4 ranks), `<evalmax>` is back after the call, the
  solver is not called when the search is skipped and the skip is noted where
  COSHADE's roulette reads it (`budgetcountlsskipped_`, the number of skipped
  searches, which a capped search does not move), and the floors of dn2fb
  (`3*(p+2)`), misqp (`3*(ncont+1)`) and dn2gb (200) apply. `ssm_local_filters`
  keeps master's dummy arguments, so an incremental `make` that recompiles only
  the files this change touches leaves every other caller's object valid.

- `test_omp_reduction.f90` runs the two spellings of a continued OpenMP
  directive on the same loop with four threads. The clause written on a plain
  comment line counts 1774060 of 2000000; the one continued with `&` and the
  `!$OMP` sentinel counts all of them. Only the corrected form is asserted --
  a race need not lose an update on any given run.
- `test_solutionset_copy.f90` covers the bound of the loop that copies the
  evaluated candidates into solutionset. With 10 candidates of which 6 came back
  usable and three of those sitting past position 6, walking `1..counter`
  reaches only 3 of the 6; walking `1..sizet` reaches all 6.
- `test_initbestvars.f90`, also built with **`-fcheck=bounds`**, covers an
  `F0` that is allocated and empty at the same time. `problem_specifications`
  sizes it from the init points whose cost the input supplied, and a `<point>`
  written without its `fx` attribute is given `DBL_MAX`, so an input all of
  whose points are like that -- every shipped one is, including
  `TEMPLATE_MINLP_CONSTRAINTS_EXAMPLE.xml` -- leaves `F0` allocated with
  length zero. `initbestvars` asked only `ALLOCATED(F0)`, which is true for
  such an array; `minloc` of it is 0, and `xbest = problem1%X0(:,0)` then read
  the column before the array. In the binary that column is the `XX0` block
  freed one subroutine earlier, which is how the task-6.6 ASan campaign found
  it: both constraints routes died in under a second on a heap-use-after-free.
  Before the fix the test aborts with *Index '0' of dimension 2 of array
  'problem1' outside of expected range (1:2)*; after it, three cases pass --
  the empty `F0`, the populated one that always worked, and no `F0` at all.
  `initbestvars` is extracted verbatim from scattersearchfunctions.f90 by the
  runner.
- `test_rng_reinit.c` (block 1z) covers the lifetime of the per-solve random
  generator. `initrngrandomserial_` and `initrngrandomparallel_` run once per
  SOLVE, not once per process: every method calls one of them at entry and
  `execute_Solver` is re-entered for every run of a suite, while `exptotal` is
  created exactly once (`main_file.c:166`). Both overwrote `exp1[0].seed` and
  `exp1[0].random` without releasing them, so each solve after the first leaked
  one `gsl_rng` (5 000 B) plus the seed array -- 300 000 B over the 60 solves of
  the noiseBBOB suite on one rank, which is how the task-6.7 MPI sanitizer
  campaign found it. The sequential campaign of 6.6 could not: every route there
  ran a single solve per process, and a one-shot 5 kB allocation reads as
  third-party noise. The test does not try to watch the heap; it counts what
  causes the leak -- three calls must release two generators and two seed arrays
  -- and it starts from a zeroed struct so that a fix which freed
  unconditionally would be caught as a double free. Both functions are extracted
  verbatim from `common_solver_operations.c` by the runner, like
  `finalize_algorithm` and `initbestvars`.
- **Not covered by a unit test:** the empty-start-set guard in
  `ssm_local_filters` (`localsolver.f90`, task 6.7). A zero-column `startset`
  makes `child_points` zero-length, `minloc` of it is 0, and
  `X0 = startset%x(:,I(1))` read the column before the array -- the same family
  as `initbestvars` above, confirmed with `-fcheck=bounds` (*Index '0' of
  dimension 2 of array 'startset' outside of expected range (1:0)*) and by
  AddressSanitizer on every rank of saCeSS and aCeSS_dist. The subroutine takes
  eleven arguments including the fitness function and the whole option tree, so
  it cannot be extracted the way the two above are; what stands in for a unit
  test is the two-node campaign, which fails on the unfixed binary and passes on
  the fixed one. WHY the cooperative reference set can be empty at that point is
  a question about the cooperative protocol and is recorded for task 6.9.
- `test_threshold_local.f90` pins `threshold_local = 1d-1`, the radius of the
  distance filter that decides whether a refset candidate gets a local search at
  all (`dismin .GT. threshold_local` in localsolver.f90). It is the one local
  option with no way in from outside -- no `<threshold_local>` element in the
  XML, no field in the C `local_options` -- so whatever `ssm_default` installs
  and `ssm_optset` carries through is what every run uses, and nothing else
  would notice a change. Four cases: the default itself, the path a real run
  takes (`<local_options>` present, no threshold given), a run with no
  `<local_options>` block at all, and a Fortran caller that does set the field
  (the merge restored in 73d2c89 -- without it the caller is ignored in
  silence). `ssm_default`, `ssm_optset` and `create_new_opts` are extracted
  verbatim from scattersearchfunctions.f90 by the runner.
- `test_bound_rules.f90` (phase 11, Task 2) covers the five bound corrections a
  COSHADE worker may draw: 1 clip, 2 reflect, 3 random reinitialisation, 4
  wrap-around, 5 midpoint with the parent. They live in one routine,
  `apply_bound_rule` in `common_functions.f90`, so that the kernel and this test
  talk about the same code rather than two copies of the same five rules. The
  load-bearing case is **rule 5 == `shadebounds_`** (`evaluationinterface.c`
  :89-101): rule 5 is what every pre-phase-11 run did, so if it drifted, a
  worker that drew it would silently stop reproducing the shipped behaviour.
  Also asserted: a coordinate already inside its bounds is never touched by any
  rule, a degenerate `lb == ub` coordinate collapses to that value instead of
  dividing by a zero width, and rule 3 lands inside the box and leaves the
  in-bounds coordinates alone.
- `test_coshade_profiles.f90` (phase 11, Task 3) draws configurations through
  the real `coshade_profiles` module and checks each one against its profile's
  ranges (`balance`, `n2`, `local_max_evals`, `n1 = n2`, `bound_rule` in 1..5)
  and against the class mask: the derivative arm is `nl2sol.dn2gb` only where
  the class supplies residuals and `fides` / `nlopt.LBFGS` only where it
  supplies a gradient, and a class that supplies neither gets two *distinct*
  derivative-free solvers. The 12-double settings message is asserted to be an
  exact round trip (`pack` then `unpack` gives back every field, doubles
  compared exactly), which is what the adaptation protocol puts on the wire, and
  config ids from successive draws are distinct. It links `test_donor_stubs.c`,
  a scripted LCG, so the draws are reproducible and the ranges are actually
  covered instead of sampled by luck.
- `test_coshade_np0.f90` (phase 11, Task 4) pins the size of the shared initial
  population on synthetic `t_eval` values, rule by rule, *with the rule id*: by
  evaluations `NP0 = 18*nvar`; by time `NP0 = min(18*nvar, floor(f*maxtime*
  NPROC/t_eval))`; and the `nvar` floor when the time budget affords fewer
  points. Asserting the id and not only the number is the point -- the three
  rules agree on plenty of inputs, and a run that reached the right size through
  the wrong rule would be reported as correct by the number alone. The probe
  median is covered in the same file, including the part that is easy to lose:
  **evaluation 1 is discarded** (it pays for the JIT, the model load and
  whatever else the benchmark library does lazily), so the median is over
  evaluations 2..10.
- `test_coshade_lineage.f90` (phase 11, Task 6) runs the reception rule on a
  6-row population through its three branches: the candidate beats the row that
  already holds its id (replace that row); no row holds the id, or the ancestor
  was better, and the candidate beats the worst row (replace the worst row,
  which **inherits** the id); neither (discard, nothing moves). Each case also
  asserts what must *not* happen -- the other rows are untouched, the displaced
  individual comes back through `replaced_x` for the SHADE external archive, and
  a tie never replaces, because the master forwards every accepted point to
  every worker and an equal cost is almost always the point this worker itself
  sent.
- `test_coshade_adapt.f90` (phase 11, Task 6) pins the master's decision on an
  adaptation request over scoreboards of 5 workers, one case per action: 1 copy
  the best worker's configuration, 2 fresh because the best already runs the
  requester's own, 3 fresh because `MAX_ADAPT` workers already run the best's,
  4 refuse (the answer is still sent, with `accept = 0`), 5 fresh because a
  worker that already adapted is asking again -- and, unlike saCeSS
  de-adaptation, it does **not** return to its origin.
  Both files compile `coshade_lineage_receive` and `coshade_adapt_decision`
  **extracted verbatim** from `coshade_cooperation.f90` by the runner (awk into
  `coshade_pure.inc`, the named constants by `sed` into
  `coshade_pure_consts.inc`), the way `initbestvars` and `finalize_algorithm`
  are: the MPI half of that module cannot be linked on the login node, and a
  re-typed copy of the two rules would stay green while the shipped pair rotted.
- `test_de_crossover.f90` holds `combine_differential_evolution`, the DE kernel
  of saCDE and hyper, **extracted verbatim** with `check_vector_in_hyper_bounds`
  (built with `-fcheck=bounds`, against `test_donor_stubs.c`): every component
  of a trial vector is its parent or its mutant, `j_rand` keeps one mutant
  component, an unnamed `<mutation_de>` keeps the parent, the result is back in
  the box, and `new_comb` has `nvar` rows. And a population too small for the
  donor draw: the kernel draws five donors distinct from the member and from
  each other, so it needs `DE_MIN_POPULATION` = 6 members, and with 1 to 5 its
  rejection loops had no legal value and spun forever (block 1de has the two
  real runs that got there). For 0 to 5 members and all four strategies the
  test asks for draw_donors' contract: the kernel returns, every trial vector is
  its parent, and the scripted RNG's draw count (`donor_stub_calls_`) does not
  move. Before the fix it never returns and the 120 s bound fails the block.

### Block 1cc — COSHADE 3-rank run (login, needs the CORE binary, ~1 min)
The phase-11 counterpart of block 1w, which proves the same things for saCeSS.
`mpirun -np 3` on the shipped `inputs/coshade_bbob_validate.xml` (BBOB f15, dim
10, seeded, evaluation-bounded), then `test_coshade_run.py` over the log and the
`results.h5` it wrote. It is the only place the parts are checked *together*:
the unit tests above each pin one rule in isolation, and every one of them can
pass while the method never reaches the code they cover.

What is asserted: the collective-init
line is there and gives `NP0 = 180` by rule 1 (18*nvar, the run is
evaluation-bounded); one `Settings:` line per worker, each naming two
derivative-free solvers (BBOB supplies neither residuals nor a gradient, so the
class mask must have kept the derivative arm out); at least one local search
went through the roulette; the population reaches 4, the LPSR minimum; at least
one `COSHADE adapt:` decision on the master; a `Reception:` line per worker with
at least one solution actually inserted, by lineage or over the worst row --
counters that are all zero mean the cooperation never happened, which is the
failure this block exists to catch. Then, structurally: `results.h5` has a
`settings` group and a `reception` group for both workers, `settings/rows` is 15
columns wide, and `results.json` carries the same rows.

It runs in the same two-subshell shape as block 1w -- the binary environment
(openmpi, hdf5, `env_vars_export.sh`) runs the solver, the gate environment
(python/3.10.8 + h5py) reads what it wrote, and the handover is a file on disk,
because the two module sets cannot both be loaded in one shell. It SKIPs, and
says so, when `bin/paralleltestbed_CORE` is not built or `mpirun` is not on
PATH.

Since 2026-10-18 block 1cc also holds its run to the output manifest
(`check_output_manifest.py`, see block 1om), with the roulette pair of its
input, `dhc,nlopt.SBPLX`, required as `local_solvers` in both merged files.

The block takes its binary from `pick_mpi_bin` (`$HPCOPT_MPI_BIN`, else an MPI
`$HPCOPT_BIN`, else `bin/paralleltestbed_CORE`), as block 1me does. Its input's budget
(60000) is not what the README quotes: with `<maxevaluation>` 100 the same run on 3 ranks
ends at 1180 in every run since 2026-11-19 -- the initial population (`NP0` 180, above the
budget, so nothing is admitted after it) and rank 1's final refinement of 1000, its
`local_max_evals` -- against 640-1640 before, as which workers tripped varied (4 runs of
3d44cf7: 640, 640, 1540, 1540).

### Block 1me — saCeSS and COSHADE spend `<maxevaluation>` in total (login, needs the CORE binary, ~1 min)
Block 1bt holds the count exchange on a harness; this block holds it on the real MPI
binary (`$HPCOPT_MPI_BIN`; else `$HPCOPT_BIN` when it links libmpi, which is how ctest
of a gnu-mpi CMake tree hands over its own binary, registered there as a required file
so that a missing one is NOT RUN rather than a green SKIP; else
`bin/paralleltestbed_CORE`; ctest of a gnu-seq tree does not register the block). The input is
`validation/manifest/make_input.sh`'s, written in the block's temporary directory: BBOB
f15, dim 10, seed 12345, `<maxtime>` 1e12 and `<vtr>` -1e30 (evaluations are the only
stop), `<maxevaluation>` E = 3000, `<evalmax>` 300; COSHADE with the roulette pair
`dhc,nlopt.SBPLX`. saCeSS and COSHADE run at np 2, 3 and 4 under
`HPCOPT_BUDGET_DEBUG=1`, and for each run the block asserts rc 0; T, the workers that say on
stderr, in the count's end-of-solve line, that they stopped the run on evaluations, is 1 to
W = np - 1; `results.json`'s `global.n_eval` equals the `TOTAL EVALUATIONS` line of stdout;
and E <= n_eval <= E + B with B = E/4 + 10 W + W L + T (L + 1), printed with n_eval/E. L is
the most evaluations one local search may make: `<evalmax>` for saCeSS, and for COSHADE the
largest `local_max_evals` its Settings lines print (the profile's factor times the dimension,
10, 100 or 1000 here) if more. Once its initial population is in, a worker evaluates only
while the run's total as it knows it is below E, so before the final refinement the run
spends past E only what the workers evaluated before they heard that E was reached -- E/4 +
10 W is a loose ceiling for that, loose because the login node's 4-CPU quota deschedules
ranks -- and the local searches already under way, at most L each; each worker that trips
the stop then makes the final refinement, at most L + 1 evaluations, which the budget does
not cap. From the bound's own account, the `; bound:` part of the same line: every worker
reached open and close (both >= 0); pre, the run's count before the final refinement (the
workers' close plus rank 0's open), is E <= pre <= max(E, I) + E/4 + 10 W + W L, with I the
ranks' open counts, and n_eval - pre <= T (L + 1); no rank says MISMATCH; every worker says
`skipped after close 0`; every worker that stopped the run says `trip role crosser` (the
role it tripped with; its end-of-solve role may be `demoted` when a lower crosser's flag
arrived after its trip), and no other worker says a trip role; and no worker that stopped
the run says `stop seen 1` (the stop probe made it a follower). A binary
without the bound prints no such part, and these checks say SKIP. And every rank printed
the count's end-of-solve line, and at np 3 and 4 each worker that stopped the run had heard
from the others: for saCeSS, counts of the other workers in its view (`view of the others N
(workers M)`, M > 0), unless no other worker had a count to send (each sent 0 and evaluated
less than its first send interval, (E - I) / (4 W), since its open: a rank the node starved,
met once on a loaded login node and said on an `ok:` line); for COSHADE, whose open seeds
every view with every rank's count by an Allgather, counts received point to point
(`received R`, R > 0), unless the seed alone had reached E. That last check is the one that
tells the run's total from the older per-rank stop for COSHADE: with L = 1000, E + B (5761
to 9783) also admits a run in which every worker stops on its own count, as master
f5f2961's binary does (3244, 3952 and 4068 at np 2, 3 and 4 in one run) and as an exchange
that delivers nothing would (about W x E); master prints no such line, and an exchange that
delivers nothing leaves M or R at 0. At dimension 10 one iteration is small against E, so
this block barely sees the overshoot the bound inside an iteration removes; block 1mh holds
that. On 2026-11-19 (np 2-4, 12 runs of each method) 3d44cf7's binary ended saCeSS at
1.00-1.17 of E and COSHADE at 1.03-1.42; with the bound saCeSS ends at 1.00-1.09 and
COSHADE at 1.00-1.41, its count before the final refinement at 1.00-1.14 (the rest is the
refinement of a worker whose `local_max_evals` is 1000). Until 2026-11-18 (master f5f2961,
the per-rank stop) saCeSS ended between 0.45 and 1.00 of E, always below it, and COSHADE
between 0.69 and 1.46 (7 and 6 runs). A launch whose rank dies inside `MPI_Init` (Open
MPI's PMIx client on a loaded login node, `OPAL ERROR: Unreachable in file
pmix3x_client.c`; block 1cc has met it too) never ran the method: the block launches it
once more and prints a `note:` line with the first error lines. Any other failure, or a
second one, is a FAIL. The cause was Open MPI's session directory under a `TMPDIR` on Lustre. Since 2026-11-25 the suite
puts that directory on node-local disk (block 1ms), and the second launch stays as a fallback.

### Block 1mh — The budget inside an iteration (login, needs the CORE binary, ~1 min)
Block 1me runs at dimension 10, where one iteration is small against E. The overshoot the
bound inside an iteration removes shows at high dimension, where one saCeSS iteration or one
COSHADE generation is a large part of E. This block runs four inputs of
`validation/manifest/make_bound_input.sh` (the evidence inputs of that overshoot) on 4 ranks
(W = 3), binary from `pick_mpi_bin`, with `OMP_NUM_THREADS=1`, `HPCOPT_BUDGET_DEBUG=1` and
`HPCOPT_ANYTIME_ALL=1`: A, saCeSS on BBOB f4 at dimension 300, dhc `<evalmax>` 200, E 3000;
B, the same with E 300, below its initial population (I = 315); C, COSHADE on f3 at dimension
200, pair `dhc,nlopt.SBPLX`, E 5000 (`NP0` 3600); D, the same at dimension 100 with E 1000,
below `NP0` = 1800. What a run spent is read from a ledger independent of the gate's own
account: `HPCOPT_ANYTIME_ALL=1` writes every counted evaluation of each rank, with its site,
to `anytime_all_id<N>.csv` (docs/output_formats.md, "The anytime record"), and a refused
evaluation is not a row. From it: R_w, a refiner's final refinement (its last block of
local-solver rows, followed only by the refinement's own re-evaluation); G1, the global phase
(the site-1 rows less one such re-evaluation per refiner); pre = rows - (R_w + 1) per
refiner; S = pre - G1; I from the workers' `Initial Pop` lines plus COSHADE rank 0's rows.
Every run must have rc 0; n_eval = TOTAL EVALUATIONS >= E; a ledger that counts 1..rows on
every rank and holds TOTAL EVALUATIONS plus one row per refiner; 1 <= T <= W; at least one
refiner, with 1 <= R_w <= L_w + 1 (the final refinement is never refused); and, from the
`; bound:` part (SKIP without it): every worker opened and closed, no MISMATCH, skipped after
close 0, the ledger's pre equal to the gate's, the ranks' open counts summing to I (the bound
opens right after the initial population), the stoppers crossers at their trip (`trip role
crosser`), no other worker with a trip role, and no stopper with `stop seen 1`. Run by
run: A, G1 <=
max(E, I) + E/4 + 10 W (3780) and some worker refused; B, G1 <= I + 10 W (345); C, G1 <=
max(E, I) + E/4 + 10 W (6280), and every worker opened and refused; D, G1 == I == NP0,
admitted 0 and refused > 0 on every worker, and rank 1 the only crosser and the only worker
that stopped the run (the Allgather at open decides it). The G1 ceilings are loose on
purpose (login node); the block prints n_eval, I, G1, S, pre, R_w, T and the gate's counters
of every run. On 2026-11-19 this branch's binary gave A n_eval 3011-3092 (G1 2679-2802), B
316 (G1 = I = 315, admitted 0), C 5202 or, once, 22471 (G1 5002; R 17469, the uncapped
refinement of a worker whose `local_max_evals` is 20000), D 1900 (G1 = I = 1800, T 1 on rank
1). 3d44cf7's binary fails the G1 check of all four (A 5216 > 3780, B 3245 > 345, C 14400 >
6280, D 7200, not 1800; when rank 3 tripped D, also "stoppers [3], not exactly rank 1") and
passes the ledger's other checks. ctest registers it next to 1me (gnu-mpi trees only,
`-L quick`).

### Mutants of the evaluation bound (2026-11-19)
Each mutant of `ls_budget.c`, `parallel_functions_cooperative_eSS.c`, `sacess.f90`,
`coshade.f90` or `parallelscattersearchfunctions.f90` was built once in a private tree (never
committed) and run through blocks 1b, 1bt, 1me and 1mh one at a time (`--only`); the
unmutated tree builds byte-identical to the branch's binary and is green on all four. Every
mutant turned at least one of them red:

| mutant | caught by |
|---|---|
| the gate is a no-op (`budget_count_gate` returns 1) | 14b, 14c; 1bt 9, 11; 1mh G1 of A, B, C and D |
| a local search's window never opened | 14d; 1bt 11 |
| saCeSS's blind estimate dropped | 14k |
| a crosser's counts never flagged | 14m; 1bt 0 |
| a flagged count never decoded | 14l |
| a follower only once its own view reaches E | 14l |
| the tie-break between crossers dropped | 14m |
| the timed refresh dropped | 14n |
| the refresh interval forced to 1 | 14g; 1bt 12 |
| COSHADE's Allgather at open skipped | 1bt 7; 1mh D (G1, stoppers, admitted) |
| close after `finalize_algorithm` | 1b static check; 1mh ledger rows (all four) |
| close never called | 1b static check; 1me (close -1); 1mh ledger rows |
| open before the initial population | 1b static check; 1me (n_eval - pre > T (L + 1)); 1mh open sum, D |
| `adapt_slave` not held (`budgetcountholding`) | 1b static check |
| the follower guard dropped from `budget_count_trips` | 14l, 14m; 1bt 13 (np 4 and 8); on the binary, 1me and 1mh "stopped the run without being a crosser at the trip" |
| the stop test not calling `budget_count_trips` | 1b static check |
| an OpenMP team's share admission dropped | 14c |
| the undo of an admission the time guard refused dropped | 14j |
| the time guard's verdict asked before the gate | 14h (`<maxtime>` 100) |
| the stop probe never asked (`peer_stopped` returns 0) | 14q; 1bt 16 (np 3 and 4, versions 3 and 8) |
| the probe not registered by `initcooperativestoppingcriteriaess_` | 1b static check |
| saCeSS's blind estimate expiring again after 0.1 s | 14k |
| the trip role never latched | 14p |
| the trip role latched after the final count's drain | 1bt 17 (np 3, 4 and 8) |
| the probe before a local search asked whenever the gate is on (a time-bound run loses searches) | 14q |
| no probe before a local search | 14q |

The last seven were run on the unit test and the harness only (the second of them on block
1b), from the follow-ups of 2026-11-19 that added the stop probe, the trip role and the blind
estimate without expiry, and then held the probe before a search to a worker that has
refreshed and pinned where the trip role is latched. Asking the probe before a search only
after a refresh by count (not by time or a blind re-check) is not caught, and is not a
defect: it asks less, never in a run bounded by time.

Under the "window" and "interval 1" mutants 1me's heard-from check failed as well; that check
can also fail on a starved rank of a loaded login node, so those two catches are not counted
above. A stopper whose role ends "demoted" (a crosser that tripped before a lower crosser's
flag reached it) was seen once in 84 queue runs at np 12 (T 1, the run correct); 1me and
1mh check the role at the trip (`trip role`, case 14p), which such a stopper reports as
crosser.

### Block 1ny — Negative and zero costs in the output layer (login, fast, no CORE binary)
`test_output_negcost.c` drives the real entry points of `src/output/output.c` through a hand-built
`experiment_total`, linked as block 1y links `test_printsolution.c` (`--unresolved-symbols=ignore-all`). A Gaussian
negative log-likelihood with estimated noise parameters (PEtab_PL_v4_0_0) is negative at its good points, and a VEP
cost is exactly 0 at the parameters that made the data (2026-10-23 negative-cost audit). **percentage**:
`matlab_plot_file_porcentage` writes every row of `percentage.csv` into the `.m` once, in order -- a row is a line
`sscanf` reads three numbers from; the -1.0 "not read" mark dropped a row whose BestFx or Percentage was exactly -1,
and the last row was always written twice; a `percentage.csv` with its header alone gives one comment line and no plot
-- it gave `" ];"` and a `.m` reading a `porcent0` it never set (delta D38). **lsaudit**: `improvelocalsolver_`'s LS_AUDIT row has `rel_improv`
`(f_in - f_out) / |f_in|`, and over `|f_out|` when `f_in` is exactly 0 -- it was written as 0 whatever `f_out` was, so
a collector of LS_AUDIT rows miscounted the searches that left (or reached from) a cost of 0. **banner**:
`bechmark_message`'s two Value To Reach lines read back exactly in at most 80 characters (`%.17g`; with `%.10lf` the
PEtab library's default -DBL_MIN read as -0 and -1e100 or -DBL_MAX as a 100- to 309-digit integer), and
`parpe_benchmarks.c` defines the five PEtab defaults as -DBL_MAX (they reach a run with the next build of
`lib_cell_cycle_petab_bench.so`; VTR_default is never a stopping target, `<vtr>` is mandatory). **scale** (the same test
built with `mpicc -DMPI2`, the half of `matlab_plot_file` only the MPI build has; no mpirun): each axis of the
convergence plot is decided by the values it shows, in the `.m` -- Y log only when every cost it draws is > 0
(`plotted_fx`), X log only when every time it draws is (`plotted_t`); both were log iff `<vtr>` > 0 -- so the same
data give the same `.m` whatever `<vtr>` is (output manifest delta D36).

### Block 1cv — The convergence CSV is opened once a run (login, fast, no CORE binary)
`printiteration_` and `printiterationcess_` run at every iteration of every method, and they opened
`<rundir>/convergence_id<N>.csv` in append mode, sought its end and closed it each time, a row due or not; on Lustre a
NIST run did 1.6-11x fewer evaluations than with its run directory on node-local scratch (finding D of the NIST
verification, 2026-10-23; strace: 39 568 `openat` in a 30-s run). `src/output/output.c` now opens the file on the
first write to its path and keeps it open (`convergence_csv`, one pointer per process) until a write to another path
(the next run of a suite) or the end of the run, and flushes every row as it writes it, so the file on disk is
complete up to its last row at every moment, as before. The end of the run (review of 2026-11-13) is `plot()`, which
every rank calls before its root rank reads every rank's CSV for the `.m` files: its first statement closes the file
(`convergence_csv_close`; `plot()` is already an entry point the replay recorder wraps, so there is no new one) -- on
NFS a reader on another node sees a writer's last rows only after the writer's close -- and a row written after that
close opens the file again, in append mode, after the bytes already there. `test_convergence_csv.c` drives the real
entry points with `fopen` and `fclose` wrapped (`-Wl,--wrap=fopen -Wl,--wrap=fclose`): a sequential run of 3000
iterations, the next run of a suite, an MPI worker's local-search and migration rows and the saCeSS master's run
directory (which cannot be opened as a file) open their file once, or try once (they opened it once per iteration:
3001, 3001, 2001, 501); every file is byte for byte the header and the rows of the format strings; every row is on
disk as it is written; the VTR latch drops the rows after the one that met it; `plot()` closes the file, a row written
after it reopens it in append mode with the bytes before it unchanged, and the next `plot()` closes it again. And the
close comes FIRST (second review of 2026-11-13: a close moved to the last statement of `plot()`, after the `.m`
writer's reads, still counted one close once `plot()` had returned): in the plain build, where `plot()` runs whole and
its `.m` writer opens the CSV with `fopen(..., "r")`, every such open during `plot()` must find the run's append stream
already closed, and there must be one. The order is checked in the plain build only: the MPI build (`mpicc -DMPI2`,
the MPI half of `initprintfile_`) calls `plot()` with `<output>` 0, because its `.m` writer is MPI code
(`MPI_Comm_size`, a gather) and the test never calls `MPI_Init`, so nothing reads the file there. A test binary that
fails a check, crashes or cannot start is named on a `FAIL:` line with its exit code. The bytes of real runs: block
1or's replay digests, unchanged.

### Block 1td — Cooperative teardown under rendezvous (login, needs mpicc, ~20 s, no CORE binary)
Every asynchronous channel of `src/method_module/eSS/parallel_functions_cooperative_eSS.c` is one posted `Irecv` per
peer and tag, re-posted only when its owner tests it from the search loop; a slot that filled after its owner's last
test leaves the next message from that peer unmatched. Below the transport's eager limit (8 252 B intra-node with
OpenMPI 4.1.1 + UCX 1.11.2 on FinisTerrae III) the sender's `Isend` completes anyway and the leftover is dropped by
`suite_drain_stale_messages`; above it the send is a rendezvous, and the destructors -- `MPI_Wait` on the own sends,
then `MPI_Barrier` -- hung for good at the end of the solve (B1: 1 759 parameters, 14 104-byte COSHADE messages;
reproduced in real runs at the default settings with 12 ranks on one core, 2026-11-13 validation). They now poll their
sends and enter an `MPI_Ibarrier`, both receiving and dropping what the peers still send on the cooperation tags; and
a worker's own wait for its previous send (`sendbestsolutionslave_`), where the same full slot stopped it INSIDE its
loop while the master waited in the barrier after its own loop, gives up once a stop is known on that rank.
`test_coop_teardown.c` is built with `mpicc` against the shipped source (eleven symbols stubbed) and run under
`mpirun -np 3`: it fills every slot on purpose (tag 150 both ways for `destroyasynchinitmasterandwindows_` -- saCeSS,
saCDE, hyper, coshade -- and tag 100 round the ring for `destroyasynchvars_` -- aCeSS_dist), checks for half a second
that every rank's second send is still pending, and passes when every call returns on every rank; a 30-s alarm turns
the old deadlocks into `FAIL`. Inside the loop it checks both halves of the worker's wait: after a stop -- the
master's (phase C) or the worker's own, `st_sent` (phase E) -- a third offer returns; with no stop known (phase D) it
still waits for the unmatched send and then goes out, which the master proves by receiving every worker's first,
second and third point in order. Payloads 16 384 doubles (128 KiB) and 1 763 (B1's COSHADE message). A pair the
transport serves eagerly exercises nothing: the phase says `SKIP` and names every such pair. At 128 KiB between the
three ranks of one node only an eager-limit override in the environment (`UCX_RNDV_THRESH` and the like) does that,
so the block turns a `SKIP` there into `FAIL`; at 1 763 doubles a `SKIP` stays a `SKIP`.

### Block 1om — Output manifest (login, needs the CORE binary, builds a sequential one, ~5 min)
`test_output_manifest.py` first. The head format inventory must equal what
`manifest/extract_formats.py` reads from `src/output/output.c` today; every
difference between the inventories of the four output layers (2023-10,
2024-03, 2026-05 and head) must be claimed by exactly one delta of
`manifest/deltas.py`; the checker must find what it should on synthetic run
directories; and the two committed 2024 excerpts must hold to their own rules.
Then nine real runs: the seven MPI methods at 3 ranks, and ScatterSearch and
shade sequentially with `<verbose> 1`. Each has a different combination of
`<detail_output>`, `<hdf5_output>`, `<json_output>` and `<logfile>`; coshade and
shade run on the roulette pair; all are time-bounded at 2 s, at dim 10 (at dim 4
hyper and saCDE used to never finish: one rank spun in the donor draw of
`combine_differential_evolution` -- not `draw_donors`, which saCDE never calls --
and block 1de now holds them to finishing there).
`check_output_manifest.py` holds each run to the head rules: the file set inside
and next to the run directory, every CSV header and row, every logfile and
stdout line, the banner order, the `.m` structure, the results.h5/json shape
with the run's `local_solvers`, and no maxtime row. A stdout line must come out
of an `output.c` format or match the one table of method-side lines,
`manifest/method_lines.py`. Each run starts in its own empty working directory
(links to `lib/` and `benchmarks/` only) and must leave it so, and the
worktree's `git status` must not change. The sequential binary is built out of
tree in the block's temporary directory unless `HPCOPT_SEQ_BIN` names one;
`HPCOPT_MPI_BIN` replaces `../bin/paralleltestbed_CORE`. A second sequential
ScatterSearch run at `<verbose> 0` must leave only the merged files. When the
block builds its own tree, it also relinks block 1or's recorder from it (it must
still link) and checks with `replay/test_recorder_coverage.py` that every
function of `output.c` another object of the build calls is recorded, or is
one of the listed functions that write nothing (today
`run_found_no_evaluable_point`). The same check runs against the MPI build
whether or not the block builds a tree: the recorder compiled with `-DMPI2`
against the objects the Makefile left next to the sources, which the MPI binary
was linked from (`test_recorder_coverage.py <worktree root> <trace_record.o>`;
an `output.o` older than `output.c` fails it). A sequential tree has no MPI-only
entry point (`printmasterocurrencesend_`), so it alone cannot say that the MPI
runs of the fixtures are fully recorded. A results.h5 the checker cannot open because
h5py is missing is a failure, not a pass. Block 1y's unit test
(`test_printsolution.c`) drives all three adaptation printers 11d7242 changed
-- `printadaptation_`, `printadaptationmaster_` (accepted and rejected) and
`printdesadaptationmaster_` -- since no run of the gate reaches the master two. Its drop test (`test_drop.c`) works in
a directory of its own under `TMPDIR`, which it names and removes, and the block holds it to that (no path under
`/tmp/` in the source, the directory under `TMPDIR` and gone after): it used the fixed `/tmp/hpcopt_droptest`,
which every suite run left on the login node.
Blocks 1x and 1cd run
the same checker over their sweeps (24 and 48 run directories), and block 1cc
over its run.

### Block 1de — DE donor draw (login, needs the CORE binary and gcc, ~1 min)
`combine_differential_evolution`, the DE kernel of saCDE and hyper, draws five
donors distinct from the member and from each other whatever the strategy reads,
so it needs `DE_MIN_POPULATION` = 6 members. With 1 to 5 its rejection loops had
no legal value and spun forever, with no clock read, MPI call or output, while
the other ranks waited in the barrier after their loops. Now a population that
small keeps every parent for the generation and draws nothing (block 1c's
`test_de_crossover.f90`). This block runs the two ways a real run got there,
each with saCDE and hyper, at 3 ranks on BBOB f1 with `<maxtime>` 2, and a hang
is the 120 s timeout of a run that takes about 10 s:
- **dim 4.** `hete_param_DE2` floored a DE slave's population at 5, and rank 1
  (`1 x nvar` members, `best/2`; hyper's rank 1 is configured by the same
  routine) hung in its first generation on every run. The floor is
  `DE_MIN_POPULATION` now, so the run must end and rank 1 must report 6 members
  on its `ID SLAVE` line. The slave adaptation's DE size is floored the same way
  where it becomes a population (`adapt_slave`), not in `init_adapt_vars`, which
  saCeSS's master also reads and logs. No run here reaches that (at 3 ranks the
  master accepts no DE adaptation), so the block holds it in the source: inside
  `adapt_slave` the floor comes before the call to `adaptation_configuration`
  that takes `size_dim_de`.
- **The initial-population clamp.** `calc_init_solt_and_refset_global` cuts
  `dim_refset` to the points the initial population really evaluated, with no
  floor. A stall of a second or more inside a slave's first evaluation makes the
  run-time guard latch on its second (its reserve is capped at half of
  `<maxtime>`), and the slave is left with 1 member (2 if the stall falls in its
  second evaluation). That is the diagnosis of block 1om's saCDE run in the gate
  of 2026-11-19 (`rc=124`, once in seven runs, not reproduced in 75). The block
  makes the stall instead of waiting for one: `fopen_stall_shim.c`, preloaded
  into the ranks with `mpirun -x LD_PRELOAD`, holds rank 1's first `fopen` of its
  `anytime_id1.csv` -- created at its first new best, inside its first
  evaluation -- for 1.5 s. No library code is touched. The run must end, and rank
  1's anytime record must hold exactly one row, which proves that the guard
  latched on its second evaluation and the run took the path of the hang. The
  runs ask for `<detail_output>` 1: with 0 and a merged format the run folds the
  anytime CSVs into `results.json`/`results.h5` and deletes them.

On master's binary all four runs hang (`rc=124`): the clamp path reproduced
every time for saCDE and hyper alike.

### Block 1or — Output replay (login, needs mpicc, ~2 min)
Seven real runs were recorded call by call by a separately linked recording
binary (`replay/trace_record.c`, `-Wl,--wrap`), and each was kept only after
the replay through this tree's `output.c` reproduced it: every file `output.c`
writes byte for byte, and stdout both ways -- every replayed line in order in
the real stdout, and every real stdout line that comes out of an `output.c`
format (and is not a method-side line) in the replay, counted
(`replay/record_fixtures.sh`, `replay/check_fidelity.py`, whose own test is
`replay/test_check_fidelity.py`, run here). The block replays
them through `src/output/output.c` and through the May-2026 `output.c` vendored
in `replay/baseline_b2`. It requires the two to write the same bytes after the
closed rule list of `replay/allowlist_b2.py` (each rule a delta with its commit;
the block prints how often each fired), and the head replay to match the
digests recorded with the fixtures. Each replay's exit code is kept and judged:
0 from head, and from b2 either 0 or what `EXIT_OK` names (May-2026's `plot()`
ended master-method runs with `exit(1)`). It is the one comparison of two output
layers the algorithm cannot spoil: both are fed the same recorded calls. No
fixture ends without an evaluable point, so that path (`noevaluablepointabort_`,
delta D20) is replayed on a synthetic trace instead (`replay/test_replay_abort.py`:
the RESULT lines, ERROR[48] and exit 48, as the run gives them). The 2026-10-23
negative-cost fixes added four rules: the targets printed with `%.17g` (D37; b2's
`%.10lf` read back and reprinted, so the value is still compared), the
convergence plot's axes decided in the `.m` (D36; both sides' axes lines and head's
`plotted_fx`/`plotted_t` tests left out, every other line compared -- the
`drop_next` action takes the `end` of each axis' `if`), and `percentage_id*.m`
left out (D38, D39: b2 wrote its last row twice), pinned by the digests and
block 1ny instead.

**After a deliberate change of `src/output/output.c`** the head digests are
refreshed from the committed traces, which stay: build the head replayers
(`bash replay/build_replayers.sh <dir>/bin head`), replay every fixture from
`<dir>` with a relative root (`mpirun -np <ranks> ./bin/replay_head_mpi
tr/<fx>/trace head/<fx>/out` when `traces/<fx>/mpi` exists, else
`./bin/replay_head_seq tr/<fx>/trace head/<fx>/out`, with `tr/<fx>/` holding the
gunzipped `trace.rank<N>`), run `python3 replay/check_digests.py head
<validation>/replay/traces --write` from `<dir>`, and add the change to
`manifest/deltas.py` (with its commit) and a rule that explains it to
`replay/allowlist_b2.py`. A change of what is *called* -- a new or changed
entry point, new context -- needs new traces: `replay/record_fixtures.sh`
records, proves and digests them anew.

## Input parity -- blocks 1p, 1r, 1s, 1t, 1u, 1uc, 1us, 1um, 1ud (login, fast)

The JSON input is converted to an in-memory XML document and read by the one
field-mapping layer both formats share (`src/input_module/json_input.c`,
`input_module.c`). These blocks measure that the two say the same thing.
`--dump-config` is the instrument: it parses with the loader a real run uses,
prints `experiment_total` as sorted `key=value` lines and exits before `MPI_Init`,
so two inputs are compared with a diff and a difference names its field.

| block | script | what it asserts |
|---|---|---|
| 1p | `test_dump_config.sh`, `test_dump_completeness.py` | the instrument: it runs without mpirun, prints typebench/dim/lb/ub, is sorted `key=value`, is a function of its input (two runs byte-identical) and keeps the parser's exit code; every field of `tools/input_fields.py` has a dump key and every key printed is a field or `DUMP_ONLY` |
| 1r | `test_json_input.py` | hand-written XML/JSON twins, one per shape (one and several points, `fx`, 17 digits, `local_solvers` in both spellings, `-0`, a dim-6000 point), and the JSON-only refusals by message: syntax errors at file:line:column, trailing documents, control characters, a non-object root, unknown keys warned once in the author's spelling, `<finish>` validated, duplicate keys, repeating arrays, numbers outside the double range; `_` comment keys ignored silently |
| 1s | `test_input_battery.sh` | the shared loader from the XML side: an over-long `<point>` is ERROR[37], `<combination>` is 1 or 2, an absent `<regenerate>` is -1, a missing `<method>`/`<problem>` is ERROR[29]/[34], ERROR[44] names `<id>` and `<migration_max_time>` |
| 1t | `test_json_schema.py` | `inputs/json/schema.json` and `include/input/input_fields.h` are what the table generates; the table keeps the rules `json_input.c` relies on (no field begins with `_`, no field of a block is `x`), shown on a table that breaks each; every `inputs/**/*.json` validates (read with duplicate keys refused); the schema refuses an unknown key, a method outside the nine, a null and a bad `local_solvers`, and accepts both `local_solvers` spellings, `_` keys and one-value vectors |
| 1u | `test_input_parity.py` | every shipped XML against its shipped twin, the five named examples against their sources, and synthetic cases converted on the spot: same exit code, same dump, same stderr; an input whose method the build refuses (31 on MPI, 32 sequential) must be refused on both routes |
| 1uc | `test_gen_json_inputs.py`, the generators' `--check` | the generator's own rules (names stay text, an integer field keeps `7.0` as text, a literal below the double range or too long for the parser stays text, `convert` never writes over an XML, `dumps` refuses NaN), every file of the input layer has LF line endings, and every generated file -- 101 twins and examples, 10 campaign files -- is what its generator writes |
| 1us | the scripts of 1p, 1r, 1s, 1u and 1um | the same, on a sequential binary |
| 1um | `test_input_matrix.py` | every field mutated: the XML, the JSON and the twin the generator writes from the XML |
| 1ud | `test_derive_input.py` | the campaign tool, against the drivers' sed lines |

Block 6 covers the 28 NIST twins the same way, through `tools/gen_nist_inputs.py`.

### Block 1us -- sequential-build input parity (login, needs a sequential CORE binary)
`test_dump_config.sh`, `test_dump_completeness.py`, `test_json_input.py`,
`test_input_battery.sh`, `test_input_parity.py` and `test_input_matrix.py` again, on
a binary built without MPI. ScatterSearch and shade exist only there: the MPI binary refuses them with
ERROR[31] before printing anything, so blocks 1p and 1u can only say that the 28
shipped inputs naming them exit 31 on both routes. Here those 28 dump and are
compared with their twins, and the other inputs must exit 32 on both routes. The
1p/1r/1s fixtures are saCeSS inputs; each script asks the binary which build it is
(a saCeSS input exits 32 on a sequential one) and measures the same fixture under
ScatterSearch there, so the blocks also pass in a ctest run of a gnu-seq CMake
build. The binary is `$HPCOPT_SEQ_BIN`, else `bin/paralleltestbed_CORE_gnu-seq` or
`bin/paralleltestbed_CORE_gnu-seq_cmake`; with none the block SKIPs and says so.
`HPCOPT_EXPECT_BUILD=seq` makes the parity script fail if the binary it was given
is in fact an MPI one.

### Block 1um -- field-mutation matrix (login, needs the CORE binary, ~25 s)
`test_input_matrix.py`. Every field of the grammar and every section, mutated the
ways an author gets it wrong -- absent, empty, another valid value, an invalid one,
`"default"` -- and written in the spellings only JSON has (a number, an array,
`true`, `{"x": ...}`, `-0`, a decimal, a whole number from 1e15 up, a 127-character
literal) next to the XML text each must equal. Both routes must print the same
dump, exit code and stderr, and so must a third: the twin
`tools/gen_json_inputs.py` writes from the XML of the case, which is what
`convert` and the shipped twins are made of -- the cases that would catch it are
the lexemes a JSON number cannot carry (`7.0` in an integer field, a literal
below DBL_MIN that rounds up to it, a 128-character text). Each case also asserts
what the field table says: a missing required field exits with its ERROR[nn] (the
matrix's `ABSENT_RC` must be the table's `required` column), an empty field exits
as `empty_rc()` says (ERROR[44] for every number), an invalid number is ERROR[44]
naming the element, `"default"` parses exactly where `accepts_default()` says, a
valid value appears in the dump -- and a case that names a dump line fails if it
does not exit 0. The JSON-only refusals (null, a key twice, a repeating array, a
number outside the double range above or below, a boolean among coordinates, a
control character, a bad key) exit 1 naming the JSON path, except inside a key
the grammar does not have: what it holds is never examined, and it is warned
about and ignored with the base input's dump. 559 cases on an MPI build, 515 on a
sequential one (detected, and measured with ScatterSearch and without
`<parallelization>`, which it does not parse). On the 8a72c22 binaries, before
this branch, the same script fails 34 and 29 cases -- every one a gap the branch
closes.

### Block 1ud -- campaign inputs (login, needs the CORE binary; `$HPCOPT_SEQ_BIN` for half of it)
`test_derive_input.py`. Seventeen units of `tools/derive_input.py` (unknown
paths refused, sections created, key order kept, numbers and names typed the way
the generator types them -- `7.0` stays text in an integer field --, `--set-json`
and its refusals -- a key twice, NaN or Infinity, null, a block that is not an
object, a key outside the grammar anywhere in the literal --, a template with NaN,
`--unset`, comment keys, the tool run as a program), then twelve
configurations of the two 2026-09-29 campaign drivers: the XML their sed lines --
copied verbatim from `run_case.sh:82-89` and `run_arm.sh:102-111` -- derive from an
XML template, and the JSON the tool derives from the template's twin with the same
settings by name, must dump identically. The `run_arm.sh` half (ScatterSearch,
shade) needs a sequential binary and prints `not checked` without one.

### Block 1ls -- log search (login, needs the CORE binary; `$HPCOPT_SEQ_BIN` for the runs)
`test_log_search_input.py`: `<log_search>` (internal note 2026-10-20-log-search-design) from the input to the run, on each
binary given, whose build it asks (`input_harness.detect_build`). Parse, both builds, `--dump-config`: the XML and
the JSON twin dump the same lines and `run.log_search=1`, an absent field dumps 0, JSON `true` is 1, and 2 or -1 is
ERROR[44] naming `<log_search>` on both routes. Refuse, a real run that ends at setup: the MPI build refuses
saCeSS and coshade with ERROR[66] (a singleton, no mpirun), the sequential build `<log_scale>` 0 and an integer
variable with ERROR[66] -- exit code, the headline and the cause line on stderr, the same on both routes. ERROR[67]
cannot be reached from an input since 2026-10-22: each of the fourteen local solvers an input may name passes the
setup in `<solver>`, and a `<finish>` and a `<local_solvers>` pair do, on both routes, and a name off the input's
list is ERROR[13] in the parser first (block 1na holds the refusal itself, with such a name); `<local_search>` 0 is
not refused whatever `<solver>` says. Run, sequential build, BBOB f1 d4 with `HPCOPT_CHECK_BOX=1`: ScatterSearch +
dhc, ScatterSearch + fides (BBOB has no gradient, so each fides search ends at its start point: what is held is that
its callback evaluates through E), ScatterSearch + misqp, shade on a dhc / nl2sol.dn2fb roulette, and ScatterSearch +
cmaes, nlopt.SBPLX, nlopt.BOBYQA and nlopt.PRAXIS (each with its solver's line on stdout: its local search ran)
finish rc 0 with no ERROR[60], print `* LOG SEARCH ENABLED: ...`, record `run.log_search` 1 in results.json and write
a natural
`/global/x` inside `[lb, ub]`; the natural twin prints no such line and records 0. The box is `[10, 1000]`,
disjoint from its own log image `[2.30, 6.91]`, so a coordinate of the method's space written without E would fail
the box check (the block asserts that the log image of each answer is outside the box; on `[-5, 5]` the shifted
log box `[0, 2.40]` lies inside it and such a defect passed); and `/global/fx` must be one of the costs the binary
counts in a natural-variant run that has `/global/x` as its one `<point>` (`HPCOPT_ANYTIME_ALL=1`), bit for bit.
BBOB has no gradient, so the two gradient NLopt solvers run the log variant on VEP P1 (85 parameters, the analytic
gradient, the box `[-5, 0]` x 84 and `[0, 2]`, which the shifted log image `[0, 1.79]` misses): ScatterSearch +
nlopt.LBFGS and + nlopt.VAR1, the same checks, and the solver's `NLopt alg=` line on stdout (eSS stops on
`<maxevaluation>` after its first iteration and the final refinement runs the solver). Every run starts in a
working directory of its own with links to `lib/` and `benchmarks/`, as block 1om's do.

### Block 1vt -- a target the start already meets (login, needs the sequential CORE binary; ~10 s)
ScatterSearch and shade stop at their first stopping check when the best of the initial population is `<= <vtr>`
(`check_stopping_criteria`, fin = 3) and report the target reached, having done next to nothing. That is what a
`<vtr>` of 0 does to a cost that can be negative -- a Gaussian negative log-likelihood with estimated noise parameters
(PEtab_PL_v4_0_0) -- at its first negative value; `inputs/TEMPLATE_CUSTOM`, `inputs/AMIGO/TEMPLATE_CUSTOM` and
`inputs/AMIGO/TEMPLATE_CUSTOM_SEC` (XML and JSON) carry `<vtr>` 0 on a customized objective that is negative
(2026-10-23 negative-cost audit; the inputs are not changed). `test_vtr_at_start.py`, both methods on BBOB f1 d4:
`<vtr>` 1e300 prints one warning on stderr naming the initial best and the `<vtr>` (`vtrmetatstart_`,
`structure_paralleltestbed.c`, called right after the initial best is known), `<vtr>` -1e30 none. And a `<vtr>` of 0
that a negative cost meets LATER, which the start cannot see (PEtab_PL_v4_0_0's initial population is positive):
BBOB f2 d4 (fopt -209.88; the initial population costs 1e3-1e6, the first local search goes below 0) with `<vtr>` 0
prints no start warning and one at the end (`vtrmetatend_`, after the main loop: stopped on `<vtr>`, `<vtr>` >= 0, the
best < 0) naming the negative best and the `<vtr>`; `<vtr>` 1e300 does not print both. An MPI binary is skipped
(these methods are sequential; the saCeSS templates among those above get neither warning).

### Block 1la -- log search x anytime record (login, needs the sequential CORE binary; ~3 min)
`test_log_search_anytime.py` holds the 2026-10-20 campaign's two features to each other on the campaign's kind
of run: AMIGO B2 (116 parameters, all drawn in log) from `inputs/AMIGO/TEMPLATE_B2_SACESS.xml`, edited as the
campaign's runner edits it, `<maxtime>` 120 s (`LA_MAXTIME` overrides it), seed 20260901, `HPCOPT_CHECK_BOX=1`
and `HPCOPT_ANYTIME_ALL=1`, four runs side by side: ScatterSearch + dhc, and shade on the dhc / nl2sol.dn2gb
roulette with `HPCOPT_SHADE_NP0=100`, each with `<log_search>` 1 and 0. Every run: rc 0 and no ERROR line on
stderr; nothing written into its working directory; `* LOG SEARCH ENABLED: ...` once and word for word in a log
run and never in a normal one; `NP0 = 100 (HPCOPT_SHADE_NP0)` once on stdout and once in `logfile_id0` of a shade
run, never in an eSS one; `log_search` and `shade_np0` (100 on shade, absent on eSS) as root attributes of
results.h5 and `run` keys of results.json; `/worker_0/anytime` there, not empty and equal to
`workers[0].anytime`; `check_anytime.py --require-equal` (R1-R7, and I1-I3: the record is exactly the running
minimum of the counted evaluations and counts what the method counts); the last record fx equal to `/global/fx`;
every `x` of both files inside `[lb, ub]`. Each pair of twins evaluates the same first 100 costs in the same order
(eSS's diverse set, shade's population of 100: both spaces draw the same points, the log variant evaluates their
natural images), and so are their records over them. A binary with only one of the two features fails it: the
log-search binary has no record and ignores `HPCOPT_SHADE_NP0`, the anytime binary ignores `<log_search>`.

## Layer 2 — Harness gate (login)
`run_validation.py` runs the synthetic providers end-to-end and emits
`results/selfcheck/VALIDATION_REPORT.md` + HDF5, exit 0/1 gate.

## Layer 3 — AMIGO integrity (login, needs CORE binary)
`test_amigo_integrity.py`, run by the suite with `--expected-fail ""` against the
`libAMIGObench.so` THIS checkout's sources build: block 3 runs
`tools/build_amigo_so.sh` into `$TMPDIR` and points the binary at the result with
`HPCOPT_AMIGO_SO` (a caller's own `HPCOPT_AMIGO_SO` wins, e.g. to measure the
deployed copy). The in-tree `bin/libAMIGObench.so` is a symlink into one shared
copy that is only rebuilt for everybody at once, so without this the block
measured whatever that copy was, not the code under test. For each
of the nine AMIGO benchmarks (circadian, 3step, nfkb, B1...B6) it evaluates the
PRODUCTION derivative path at an IN-BOUNDS point — the geometric mean of the
bounds in the benchmark's own XML, selected by `<typebench>` AND `<id>` — and
asserts the size invariants (cost-only leaks nothing; `size_r == m`;
`size_j == m*dim`; `size_grad == dim`) AND the numbers: cost, R and g finite, no
DBL_MAX in R, `cost == ||R||^2`, `g == 2 J^T R`, `g` not identically zero, and
agreement with the benchmark library's own `compute_gradient` where it exposes
one. `GSTATUS` in the dump is mandatory and the library cross-check only runs
where it says `ok`, so a refused gradient is reported once instead of twice. It
is the regression guard for the `calcramigo_` fail-path overflow fix (B2 used to
crash here) and for the derivative plumbing as a whole.

Two benchmarks fall back to the size-only `check_plumbing` and say so in their
line: one with no XML bounds (3step), and one whose Jacobian dump would be
enormous — B1, `dim = 1759`, whose value-level check cost millions of numbers as
text and nearly exhausted the 900 s subprocess timeout (task 3.8a lowered the
cutoff to `dim*dim > MAX_J_ELEMS`).

Current state, exit 0: all nine PASS (B1 and B3 were KNOWN FAIL until the
sensitivity fixes of 2026-10-22, see "Known layer-3 failures" below). circadian
and B6 used to be red and are not any more — circadian
because the bounds XML is keyed by `<typebench>` as well as `<id>` (the
`dim mismatch: file=6 model=13` line was the harness reading the 6-parameter
MINLP template), B6 because `--derivcheck` now dumps the production `2 J^T R`
instead of the library accessor B6 does not have.

### Block 3s — AMIGO sensitivities against finite differences (login, ~5 min, no CORE binary)
`test_amigo_sensitivities.py` builds `libAMIGObench.so` from the checkout
(`tools/build_amigo_so.sh`) and `amigo_jac_probe.c` (a small dlopen driver linked
like the CORE binary: HDF5 1.8.12 and GSL whole-archive, the system OpenBLAS),
and checks the Jacobian of the three BioPreDyn problems on which every
derivative-based local solver failed until 2026-10-21 -- B5 at the campaign's
best point (non-finite before), B3 at the MATLAB optimum and B1 at the saCeSS
optimum (identically zero before) -- against central differences of the
residuals at a tighter reference tolerance (`AMIGO_RTOL`/`AMIGO_ATOL`), with two
steps, on the columns the two steps agree on (1e-2): J finite, the sensitivity
solve succeeded, and median column error / gradient cosine within 1e-2 / 0.9999
for J at the reference tolerance (B5, B3) and 5e-2 / 0.99 for J at the
benchmark's own tolerances (all three). It also locks the cost of every AMIGO
benchmark (circadian, 3step, nfkb, B1-B6) at 30 fixed points
(`fixtures/amigo/cost_reference.txt`) to the bits the deployed library gave --
the objective of every running campaign -- and checks that `AMIGO_MAXERRFAILS`
reaches the integrator. RED on the sources before the fix (B5 non-finite, B3 and
B1 zero, `AMIGO_MAXERRFAILS` ignored), GREEN after:
internal note 2026-10-22-amigo-sensitivities.

### Block 3t — AMIGO time guard (login, ~3 min; the sequential CORE binary for its run)
One AMIGO evaluation is a CVODES solve per experiment, and on BioPreDyn B4 one can
run for minutes -- the step size collapses to ~1e-322 in a state solve that then
takes the 1e6 steps of `ivp_maxnumsteps`, to ~1e-12 in a forward-sensitivity solve --
and nothing outside the solve could end it: runs went past `<maxtime>` and their queue
limit (internal note 2026-10-22-amigo-time-bound). `test_amigo_time_guard.py lib`
builds `amigo_time_guard_probe.c` against the library built from the checkout (or
`$HPCOPT_AMIGO_SO`) and checks that it exports `amigo_set_time_guard`; that a guard
that never says yes leaves the cost, the residuals and the Jacobian bit for bit as
with no guard (B2, B4, B5, nfkb, 3step, circadian; costs against
`fixtures/amigo/cost_reference.txt`); that a guard saying yes from the start makes
cost and residuals DBL_MAX and the Jacobian zero at once; and that a guard saying yes
1 s into the call stops the two slow B4 solves of `fixtures/amigo/points_B4_slow.txt`
-- a state solve that collapses at t = 2.47 (~50 s unguarded) and a sensitivity solve
of ~43 s whose residuals take 0.5 s -- within 0.6 s of the yes, not evaluable, the
residuals untouched. Through the CORE binary's own evaluator (`evalSBAMIGO_wrapper`,
compiled into `amigo_dl_eval_probe.c` with `ls_budget.c`): a gradient at B4's guess is
the cost, residuals and gradient, a Jacobian alone (NL2SOL's) is handed on; at the
fixture's `res_fail`, whose state solve fails in 4 ms, a gradient makes no sensitivity
solve after it (that solve ground for ~6 min: the LBFGS "stall" of the local-solver integration); a gradient cut by
a 1-s `<maxtime>` is not evaluable as a whole and says so. `run`/`check`: a 4-s ScatterSearch run of B4 through the
sequential CORE binary, whose two `<point>`s are B4's geometric mean and the
collapsing point, ends with rc 0 within 6 s of its `<maxtime>` (it took ~55 s), says
on stderr that an evaluation was stopped, keeps no anytime row past `<maxtime>`
(`check_anytime.py` passes) and ends at the geometric mean's cost.

### Block 3p — PEtab sigma residuals (login, ~10 min; the shared PEtab build, no CORE binary)
PEtab_PL_v4_0_0 estimates 17 noise parameters, so its cost carries `0.5 sum(log(2 pi sigma^2))`, a term of x that
AMICI's plain residuals `(y - m)/sigma` do not: nl2sol and fides.gn minimised `0.5 ||R||^2`, whose minimum in sigma is
at infinity (negative-cost audit 2026-10-23, item 13). Its glue asks AMICI for the sigma residuals
(`Model::setAddSigmaResiduals`, a second residual `sqrt(2 log sigma + 50)` per measured point), after which
`cost - 0.5 ||R||^2 = N (0.5 log 2 pi - 25)` is a constant. The deployed `lib_cell_cycle_petab_bench.so` is one shared
build, so the block builds a private one from this checkout's glue (`tools/build_petab_so.sh`, reading the shared
build's other objects; from 769ea2f's sources it reproduces the deployed library's cost, residuals, gradient and
Jacobian bit for bit on the five variants) and measures it with `petab_sigma_residuals.py` at 13 points of v4.0.0 and
11 of v3.0.1 (nominal, 1 % and 5 % of the box around it, the noise parameters scaled, two uniform in-box points): on
v4.0.0 the offset is the same at every point (2.7e-15 of the largest cost; the deployed library's moves from -18967 to
+6948, printed for the record), and on v3.0.1 every cost and residual is the deployed library's bit for bit. The
Jacobian of the sigma rows is held to finite differences by `validate_petab_jacobian.py --point file` at
`nominal:0.01:12345` (outside the gate: a forward-sensitivity pass of 90-160 s per point). And **an unfinished
simulation** (2026-10-23 review): `runAmiciSimulation` does not throw when the integration fails, it sets
`rdata->status`, and `res` keeps 0.0 at every measured point it did not reach, which the residual and Jacobian
passes passed on as residuals -- a failed simulation looked better to nl2sol than any real one, more so with the
sigma residuals. The glue now hands back nothing when a condition's status is not `AMICI_SUCCESS`. At 10 corner
points (`points --corners`, the nominal point last) every residual pass is complete and the Jacobian pass at the
first, every coordinate at its upper bound (the forward-sensitivity solve does not finish: CVODES' corrector fails to
converge at t = 18585), hands back no vector (`unfinished --min-empty 1`); the deployed library's truncated vector is
printed for the record. And **the Jacobian pass must finish** (2026-10-25): with the sensitivities in CVODES' local
error test, AMICI's default, the pass did not finish at the nominal point nor at 277 of the 280 PLANG_4.0.0 campaign
best points (out of steps or repeated error-test failures), so nl2sol.dn2gb never got a Jacobian; the glue keeps them
out of that test (`PL_4_0_0_JACOBIAN_SOLVER`). At the nominal point and at nominal + 1 % of the box (seed 1) the pass
must hand back a finite Jacobian, and at the second, where the adjoint gradient exists, `J^T R` must match it
(`petab_sigma_residuals.py jacobian`: median relative error over the components <= 1e-4; measured 2.1e-7). Two
forward-sensitivity passes (~100-130 s each) bring the block to ~10 min.

## NIST StRD — suite blocks 4, 5, 5b, 5c and 6 (login, fast)

**These block ids are not "Layer 4" and "Layer 5".** The Layer numbers above
and below are older than the NIST family and two of them name QUEUE layers;
`run_all_tests.sh` block ids are a separate sequence and 4, 5, 5b, 5c and 6 are
the NIST ones. Run any of them alone with
`bash validation/run_all_tests.sh --only 5c`.

The five together are a ladder, and each rung asserts something the rung below
cannot. Reading them in order is the fastest way to find out *where* a NIST
regression is: in the vendored C++, in the C seam, in the framework callback, in
the file between the callback and a solver, or in the shipped inputs.

| block | what runs | what it would catch that the others would not |
|-------|-----------|-----------------------------------------------|
| 4 | `make nist-tests` — the nine upstream test programs of the vendored port (`benchmarks/nist/test/*.cpp`), against the MATLAB-generated goldens in `test/golden/` | the port disagreeing with its MATLAB original: a mistyped model, a wrong analytic Jacobian, a contracted FMA |
| 5 | `validation/test_nist_bench.c` — `setup_nist_benchmark` and `nistfunction` in C, all five flag combinations, all 27 ids | the *callback* mis-sizing or mis-filling what the port handed it: `size_r`/`size_j`/`size_grad`, column-major `J[i + j*m]`, `g == 2·JᵀR`, the cost bit-exact on all three routes, `ls_gn_convention("nist") == GN_SSQ`, the non-evaluable sentinel; `<log_scale>` 1 accepted on all 27 ids with `<log_search>` 0 and 1, box, start points and certified point unchanged (it was ERROR[46], exit 46, until 2026-10-23) |
| 5b | `run_validation.py --provider nist --ids 1,7,18,26` — gradient and Jacobian against central differences, through `CORE --derivcheck-nist` | a derivative that is right against the golden file and wrong against the cost the library actually evaluates. Blocks 4 and 5 both compare analytic against analytic; this one differentiates the shipped objective numerically and knows no mathematics about the models |
| 5c | `test_nist_derivcheck_negative.py` — four defects injected into the provider, 16 verdicts, all of which must be red | **5b having stopped being a gate.** See below |
| 6 | `gen_nist_inputs.py --check`, then `--dump-config` over all 56 shipped files and their XML/JSON twins | a hand-edited or stale file under `inputs/nist/`, a box that moved in the port without the inputs being regenerated, a twin that parses to a different configuration |
| 6f | `CORE --localsolve-nist <solver> <id> <start> <log_search>` (`src/localsolve_nist.c`): one local search from an official start point -- misra1a: nl2sol.dn2gb and fides.gn in natural coordinates and fides and fides.gn in the log variant, from both start points; dhc, the five NLopt solvers and cmaes from start 2, through `call_local_solver` (`localsolve_one.f90`); misqp on boxbod from both -- each to the certified SSR; dhc and misqp in the sequential build (`HPCOPT_SEQ_BIN`, else `bin/paralleltestbed_CORE_gnu-seq`, else `bin/paralleltestbed_CORE_gnu-seq_cmake`, block 1um's order; until the review of 2026-11-13 only `HPCOPT_SEQ_BIN`, so a gate run without it skipped them), which the MPI build refuses cleanly (their searches test for cooperative migration messages), and the block names that sequential binary, its path and md5, since nothing ties one found in `bin/` to the tree under test (`make clean` spares `*_cmake`, and CMake writes into the source `bin/` by default). The block's binary is `HPCOPT_BIN`, else `bin/paralleltestbed_CORE`, else that sequential build, so a tree with only a sequential build (`make clean; make BENCH=CORE TOOLCHAIN=gnu-seq`) runs every check in it, the MPI build's two refusals aside (until the second review of 2026-11-13 it SKIPped the whole block); under the default `make BENCH=CORE` alone, with no sequential build and no `HPCOPT_SEQ_BIN`, the dhc and misqp checks SKIP and say so; a name off the input's list of local solvers is a usage error; a start point of the caller's, `x:<v1>,...,<vn>` in natural coordinates (2026-11-13: the points where a wrapper's defect shows are not NIST's own), is the search from start 2 when it spells start 2, and a usage error when it has the wrong number of values or leaves the box | a local solver that no longer reaches a certified optimum from NIST's own start points -- the reference test of a local solver -- and, in the log variant, fides' E map and chain rules broken end to end on a residual problem (until 2026-10-23 an input could not reach the log variant on this family, ERROR[46]; since then `setup_nist_benchmark` accepts `<log_scale>` 1, block 5's section 6) |
| 6g | `CORE --localsolve-nist` from points where a wrapper's defect shows (2026-11-13; internal note 2026-11-13-to-master): A. gauss1 with its third Gaussian far outside the data, where NL2SOL's step is NaN -- with `HPCOPT_CHECK_BOX=1` the run is quiet, the search ends after at most 3 evaluations at its start, with the one-time warning; B. nl2sol.dn2gb on eckerle4's plateau (singular convergence, IV(1) = 7, X a step never evaluated, 2.35 times the start's cost) and in the log variant from the gauss1 point, and dhc on misra1d from a point it cannot improve (2 and 20 evaluations, sequential build, found and named as in 6f, as the block's binary is: a tree with only a sequential build runs every check, `make BENCH=CORE` alone SKIPs the dhc ones), where its unit box handed the start back a few ulps away: the start handed back bit for bit (`xsame=1`); C. dhc on mgh10 with `<evalmax>` 1, 3 and 30 from points where the evaluation that reached the budget was an improvement: at most `<evalmax>` evaluations, the start's included; F. dhc on mgh10 from starts whose cost is above 1d30 (7.5e40, and the port's DBL_MAX): at `<evalmax>` 1 the start itself after one evaluation, at 50 the same search under two malloc fill bytes and not above its start (review of 2026-11-13: dhc adopted its never-written trial vector) | a wrapper that hands an objective a point that is not one, or spends a search's budget on it (A); a search that hands back a point worse than its start (B); a local solver that spends more than its budget (C); a search whose result is heap contents (F) |
| 6h | `CORE --localsolve-nist fidesc <id> <start> <log> 5000 60` (`validation/fidesc_nist_sweep.sh`): the 27 NIST problems from both official start points, in natural coordinates and in the log variant, with the settings of fides-cpp's own NIST sweep (`<evalmax>` 5000, 60 s per search), on the block's binary and, when it is another file, on the sequential build (found as in 6f), so both toolchains are measured; every search must exit 0 with its LSNIST line and exactly one adapter line `fidesc gn=0 exit=<code>` with a documented code (1, 2, 3, -1..-7; -100 is a FAIL), and at least the measured number per space must reach the certified SSR (fidesc runs fides 0.8.2's default absolute tolerances, so its counts are its own; fides-cpp's fides: 48/54 in each space). `OPENBLAS_NUM_THREADS=1` | fidesc's adapter, dispatch or linked backend broken end to end on residual problems; a search that ends outside the codes the adapter documents; a regression of even one search that reached the certified optimum |
| 6i | Block 6h for `fidesc.gn` (`FIDES_FUN_FGH` with the class's Gauss-Newton Hessian, NIST 2 JᵀJ, no update scheme): same sweep, binaries and rules, adapter line `fidesc gn=1`; fides-cpp's fides.gn: 53/54 in each space (its miss, mgh17 from start 1, defeats nl2sol too) | the Gauss-Newton mode's Hessian or convention broken end to end; a regression of a search that reached the certified optimum |

### Block 5c and why a negative control is not optional here

The NIST boxes span four orders of magnitude per parameter and cross zero, and
the family's gradients have components ten orders of magnitude apart. The
generic verifier could not say anything true about that, so task 7.6 relaxed it
in four places, each opt-in and each default-preserving for the synthetic
providers of block 2 (`derivcheck/finite_diff.py`, `derivcheck/verify.py`):

1. the finite-difference step is `rel · scale[i]` with a provider-supplied
   scale — the old `max(1, |x_i|)` is a step of 1e-6 for a parameter whose
   entire box is `[4.6e-05, 5.5e-03]`, and it reported a **1.635e-01** "error"
   against a Jacobian that is analytically exact;
2. a provider may declare the magnitude its derivatives are judged against
   (the Jacobian's column maximum, `2·Σ|J||R|` for the gradient) instead of
   `|value|`;
3. one finite-difference step per component, from the sweep already computed;
4. an entry the differences do not resolve is excluded and **counted as a
   SKIP**, never as a pass.

Every one of those makes the check easier somewhere. Block 5c is the standing
proof that they did not make it easy enough to miss a defect: four defects ×
the same four ids 5b runs = 16 verdicts, and the block fails unless all 16 come
out red.

| injected defect | the real mistake it stands for |
|---|---|
| `ScaledGrad` (g → g/2) | the convention defect this family exists to prevent: the gradient of `Σr²` reported as if the cost were `½Σr²`. `ls_gn.c` records NIST as `GN_SSQ` for exactly this |
| `ScaledJac` (J → 1.5·J) | a Jacobian off by a constant: a units or chain-rule slip |
| `FlippedGrad` (one sign) | the smallest defect the relaxations could plausibly hide |
| `TransposedJac` | a row-major read of the column-major `J[i + j·m]` the library writes — invisible when `m == n`, which no NIST problem is |

A **GREEN** line in block 5c is a failure, not a pass: it says the harness would
have accepted that defect in the library. The block prints one line per verdict
and ends with `negative control: 16/16 injected defects caught`.

It costs ~20 s, and it is deliberately not a `tests/unit` case: the defects have
to travel through the real provider, the real dump format and the real binary,
because three of the four relaxations live in code paths a synthetic provider
never takes.

### Environment and the binary these blocks run

Blocks 4 and 5 compile and run C/C++ only. Blocks 5b, 5c and 6 need the CORE
binary; 5b and 5c load the **gate** environment (`python/3.10.8`, for numpy)
and the provider hands the binary *subprocess* the `python/3.9.9` library path,
because the two module environments exclude each other and the binary is linked
against `libpython3.9`. Block 6 loads the binary environment, because it also
needs the compilers for `make nist-info`.

`$HPCOPT_BIN`, when set, names the binary blocks 5c and 6 exercise (same hook as
1p/1r/1s/1u/3); unset, both use the one the Makefile builds. 5c resolves it from
`validation/`, which is where the provider calls `abspath` on it, so a relative
path means what it looks like.

### What these blocks do NOT cover

- **Convergence.** None of the five runs an optimisation. That is the queue
  campaign of task 7.7 (`inputs/nist_suite.xml`, three solvers × three seeds),
  written up in internal note 2026-09-15-phase7-nist.
- **The other 22 ids through 5b/5c.** Ids 1, 7, 18 and 26 go through the
  finite-difference harness; the remaining 23 are covered by blocks 4, 5 and 6
  only. Adding an id to 5b costs about a second and to 5c about five.
- **`bennett5` at `bound_lo`.** Two of its 38 checks in 5b are a recorded SKIP:
  no step of the sweep gives a stable difference quotient there
  (`(b2+x)^(-1/b3)` with `1/b3 ≈ 10.7` at the bottom corner). The LSQ identity
  and the two cost routes *are* checked at that point. A solver can reach it.

## Layer 4 — Real-model derivative validation (QUEUE)
Analytic derivative vs central FD on the actual models.
- **AMIGO** `validate_amigo.py` (circadian): gradient 2·JᵀR & Jacobian vs FD over
  a point battery + step sweep; GN Hessian sym+PSD. DQ baseline ~1% (F1 target
  <1e-5 once analytic amigoSensRHS_* is wired). Report: `results/deriv_amigo/`.
- **PEtab** `validate_petab.py` + `petab_gradcheck.sh` (PLANG; the job is not in the public snapshot): adjoint gradient vs FD on
  top-K |g| components. **PASS at machine precision (median rel 4.4e-12).**
  `--point` chooses the base point: `zero` (the default and the baseline for
  v3.0.0-v3.2.0), `midpoint`, `random:<seed>`, `nominal[:<fraction>:<seed>]`. At a
  box point the step is a fraction of each component's own box width over a
  ladder 1e-3...1e-6, because v4.0.0's widths span ten orders of magnitude, and a
  component counts only where the ladder agrees with itself. **v4.0.0 cannot be
  checked at `zero`** (that is its sigma = 0 corner, cost = +inf) and it has no
  gradient at the bounds midpoint or at some random in-box points — the adjoint
  backward solve does not converge there, and the benchmark says so by returning
  a finite cost with `size_gradient = 0`. Its **default base point is therefore
  `nominal:0.01:12345`**, the one the GREEN claim rests on; a bare
  `validate_petab.py 4 12` used to default to `midpoint` and report FAIL on a
  library that was working correctly.
  At a box point the verdict is **per block and per component**, not one median:
  33 of the ~74 resolvable components are observable/offset/noise parameters that
  never pass through the backward solve and sit at 1e-12...1e-6 whatever happens,
  so a median over all of them cannot fail. Every block's own median must be
  under 1e-2 AND no resolved component may exceed 1e-1; components with an
  identically-zero AMICI sensitivity (200 on v4.0.0) are named and excluded
  rather than averaged away. `HPCOPT_PETAB_GATE_RED=<first>:<last>:<factor>`
  injects a deliberate fault into the analytic gradient so the gate can be shown
  to fail: `164:260:2` (the initial-condition block doubled) is the recorded RED
  run. See internal note 2026-09-14-petab-v4-gradient.
- **PEtab** `petab_gradient_absent.py`: the one thing `validate_petab.py` cannot
  show, because `--derivcheck-petab` takes the printed COST from a separate
  cost-only call. It loads the `.so` with ctypes, sets `PARPE_OPTION_SOLVE=0` —
  the production gradient mode — and prints `value` and `size_gradient` straight
  out of `cost_eval_petab`. The contract: at a point where the v4.0.0 adjoint
  fails, the cost is FINITE and `size_gradient` is 0 ("this cost, no derivative
  here"), while a genuinely non-evaluable point is still `DBL_MAX`. Needs the
  built `.so` and `source env_vars_export.sh`; no CORE binary.
  **`--expect finite-nograd|finite-grad|dblmax` is MANDATORY** — which state is
  correct depends on the point and only the caller knows it; omitting it is a
  usage error (exit 2), a wrong state exits 1. Task 3.8b moved it INTO the login
  suite as block **1o**, at two points that fail in opposite directions:
  `--point midpoint --expect finite-nograd` (the adjoint does not converge) and
  the bench-4 default point `--expect finite-grad` (it does). ~45 s for the
  pair.
- **PEtab** `validate_petab_jacobian.py`: residual Jacobian COLUMN by COLUMN vs a
  central FD of the residual vector, over a ladder of step sizes, against the
  integrator noise floor the run measures for itself. Answers audit D9, which the
  two checks above cannot: both compare scalars, and `J^T R` hides a wrong column
  whenever it cancels. **v3.0.0 midpoint median 3.5e-4 (top 20) / 6.7e-4 (all 143),
  v3.2.0 midpoint 2.8e-5 — PASS**, with one column genuinely wrong
  (`ic_wt_cell__CCND`, zero sensitivity in AMICI, not in our wrapper). It drives
  the benchmark `.so` through `dlsym` rather than `--derivcheck-petab`, because
  that dump prints only a fingerprint of J and pays for a sensitivity solve on
  every finite-difference point. Runs on the LOGIN node in 21 s (top 20) or 69 s
  (all 143), but needs `source env_vars_export.sh` and the built
  `lib_cell_cycle_petab_bench.so`, so it stays out of `run_all_tests.sh` for the
  same reason `validate_petab.py` does. Report:
  internal note 2026-09-14-petab-jacobian. `--h-scale` (auto: box-relative for
  v4.0.0, absolute for the rest) and `--point nominal` were added by task 3.9;
  v4.0.0's columns are only checkable at the nominal point, because at every box
  point the forward-sensitivity pass returns residuals from a different
  simulation than the residual-only pass — which the script measures and prints
  as `NOT the same simulation` before it grades anything.

## Layer 5 — Functional convergence (QUEUE)
A gradient-based solver actually converges on a model whose derivatives are green.
- **AMIGO** `amigo_func2.sh` (B2 saCeSS): dhc / nl2sol.dn2gb / nlopt.LBFGS, 4 reps.
  Result: nl2sol 3/3 segfault→**4/4 VTR**, LBFGS 2/3→**4/4 VTR**, dhc 4/4.
- **PEtab** `petab_func.sh` (PLANG saCeSS; the job and its inputs are not in the public snapshot): dhc / nl2sol.dn2fb / lbfgs. The `.so`
  does expose residuals (`evalSB_residuals`) and an analytic residual Jacobian
  (`evalSB_jacobian_raw`), so `nl2sol.dn2fb`, `nl2sol.dn2gb` and `fides.gn` have
  something to run on — **for v3.0.0-v3.2.0**. **Not for v4.0.0**: there is no
  Jacobian at any box point tried (the augmented forward pass runs out of
  `/amiciOptions/maxsteps`), and where the Jacobian does exist
  `J^T R` is short by the derivative of the `½Σ log(2πσ²)` term on that variant's
  17 ESTIMATED noise parameters, so a Gauss-Newton step built on it minimises
  `½‖R‖²` rather than the cost and pushes σ upward in 17 of 294 coordinates.
  LBFGS/VAR1/fides use the adjoint gradient and are unaffected
  by that, but on v4.0.0 must expect to be told there is no derivative at a
  point.
- **VEP** `vep_func.sh` (P1 saCeSS): dhc / lbfgs (FD gradient).

## Layer 6 — JSON == XML end to end (QUEUE)
`validation/job_json_xml_e2e.sh <ess|shade|sacess|coshade> <out> <binary> [<maxevaluation> [<xml> <json>]]`,
submitted from the repository root. For a template pair -- an XML input and its
JSON twin, AMIGO B2 by default -- one input is built by the 2026-09 drivers' sed
lines and one by `tools/derive_input.py` from the twin; their dumps must be
identical, then xml_1, xml_2 and json_1 run with the same seed and an evaluation
budget, and `validation/cmake_h5_compare.py` compares results.h5 (clocks, `log`,
`output_dir` and `input_file` skipped): xml_1 vs xml_2 says whether the method is
bit-reproducible at all, xml_1 vs json_1 is the verdict. ScatterSearch and shade
run on a sequential binary at one process, saCeSS and coshade on the MPI binary at
two ranks. When the two XML runs differ, a supplementary comparison (labelled
`+++`, not the verdict) leaves out the columns a dataset's own `columns`
attribute names as clocks -- coshade's `settings/rows` "time", which
`cmake_h5_compare.py` cannot recognise by name. `job_json_xml_e2e.sh compare
<out>` repeats the comparison alone.

## Applicability matrix (which solver works per problem class)
| class      | cost | residuals (nl2sol) | gradient (LBFGS/VAR1) | Hessian |
|------------|------|--------------------|-----------------------|---------|
| AMIGO      | yes  | yes (R, analytic J via CVODES) | yes (2·JᵀR) | GN 2·JᵀJ |
| PEtab/parPE| yes  | v3.x yes (R + analytic J, columns validated); **v4.0.0 no** (no J at box points; J^T R lacks the log-sigma term on the 17 estimated noise parameters) | yes (adjoint; v3.x 1e-12, v4.0.0 1e-5 where the backward solve converges and ABSENT where it does not) | (GN/FIM future) |
| VEP        | yes  | NO (scalar NLP)    | yes (central FD)      | — (BFGS internal) |

## Environment
`run_all_tests.sh` needs NOTHING loaded: each block runs in a subshell that
loads its own environment and exits with its own verdict, which the runner folds
into the overall exit code exactly as before. The two environments are mutually
exclusive, which is why the suite could not have just one:

| block | environment | why |
|-------|-------------|-----|
| 1, 1b-1h, 2 | `module load cesga/2020 gcc python/3.10.8` | pytest and h5py live in `~/.local/lib/python3.10/site-packages`; the compiled unit tests need gcc/gfortran |
| 1t, 1uc | the same gate python | `jsonschema` 4.17 for the schema; the generators are pure python |
| 1i, 3 | `module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl`, then `source env_vars_export.sh`, then `LD_LIBRARY_PATH=.../python/3.9.9/lib` | these two RUN the CORE binary, which is linked against python/3.9.9, OpenMPI, boost and the parPE Ipopt/HSL tree |
| 3s | the gate environment (`cesga/2020 gcc python/3.10.8`) | gcc builds the AMIGO library and the probe; numpy compares the matrices; no CORE binary |
| 3t | the gate environment for the library checks and `check`, the binary environment for `run` | the probe needs gcc; the 4-s B4 run is the CORE binary's; h5py reads its results |
| 1p, 1r, 1s, 1u, 1us, 1um, 1ud, 6 | the same binary environment | they run `--dump-config` of the CORE binary; their python is the binary environment's 3.9 and pure stdlib |

Before this was done, whichever of the two the caller had loaded last decided
which half of the suite failed, and neither failure named the real reason: with
the binary's modules the gate dies on `ModuleNotFoundError: No module named
'h5py'` (which reads as a broken gate), and with `python/3.10.8` the binary
cannot resolve `libpython3.9` and block 1i skips itself.

`module` itself is the one precondition the script cannot provide. It is an
exported Lmod shell function here, so `bash validation/run_all_tests.sh` from a
login shell inherits it; a shell that did not get it falls back to sourcing
`/usr/share/lmod/lmod/init/bash` or `/etc/profile.d/modules.sh`, and if neither
is readable the script says so once and exits 2 instead of letting twelve blocks
fail for a reason none of them names.

Open MPI's session directory is the one piece of the environment the script sets for every block. It sources
`validation/ompi_session_dir.sh`, which exports `OMPI_MCA_orte_tmpdir_base=/tmp`, so mpirun does not start up through a
`TMPDIR` on Lustre. The helper does nothing when the caller has already chosen a tmpdir parameter, or inside a SLURM
job. Block 1ms says why, and checks the setting on a real launch. A script that launches mpirun on a login node outside
this suite should source the same helper, as `cmake_equivalence_run.sh` and `test_mpi_requests.sh` do.

Block 1i also distinguishes WHICH shared library fails to resolve: an
unresolved `libpython3.9` is the run environment's business and stays a SKIP,
while anything else (`libmisqp.so`, `libnlopt`, `libamici`, `libmpi`) is a
broken build and FAILs -- reporting that as a SKIP is how a binary that cannot
run at all used to walk past the block in silence.

Queue jobs still load their own modules (see the `job_*.sh` scripts):
- AMIGO/BBOB: `module load cesga/2020 gcc openmpi/4.0.5_ft3 hdf5/1.12.1 imkl` +
  `LD_LIBRARY_PATH=.../python/3.9.9/lib`.
- PEtab & VEP: additionally `source env_vars_export.sh` (boost/1.68, parPE
  Ipopt/HSL, python). Use saCeSS (parallel) not sequential ScatterSearch under
  srun.

## Known layer-3 failures
None since 2026-10-22. Until then two were named on the command line
(`--expected-fail B1,B3`): `calcjamigo_` came back with an identically zero
Jacobian, the framework refused to expose `g = 2 J^T R = 0`, and the harness
reported exactly that (B3 `no gradient exposed (jacobian-identically-zero)`, B1
`size_j 0 != m*dim 9287520` from `check_plumbing`). The causes were three, all in
the AMIGO library: CVODES' internal difference quotient for the sensitivity
right-hand side (absolute parameter increments, and states pushed below zero,
B3 and B5), the sensitivities not restarted across a control time (B1, and the
state resets of B3), and B1's observable-sensitivity function, which never
filled `sens_obs` (internal note 2026-10-22-amigo-sensitivities; block 3s checks
the numbers). `--expected-fail` stays as the mechanism for the next standing
failure: a benchmark listed there that passes says so in its PASS line.
circadian and B6 were on this list once and were harness defects, not model
defects (task 3.5).
