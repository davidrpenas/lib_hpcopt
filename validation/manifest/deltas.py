"""Every difference between the output layers this library has had.

Versions, oldest first (rules.py has the md5 of each output.c):
  v2023  output.c of 2023-10-31 -- the Jan-2024 saCeSS runs of P24/output/old_results
  v2024  output.c of 2024-03-19 (P24) -- the Apr-Aug-2024 shade runs
  b2     output.c of 2026-05-12 -- the pre-git tree of May 2026
  head   src/output/output.c

kind: breaking (an existing file or line changed or went away), added (a new
file, line or switch), removed, restored (back to the 2024 behaviour),
value-fix (same format, a value that was wrong is now right), regression
(wrong now, right before).

claims: the (stream, format) pairs of formats_<version>.tsv the entry accounts
for, as (transition, stream regex, format regex) with the format regex matched
against the format as spelled in the source (backslash escapes kept).
test_output_manifest.py requires that every difference between two consecutive
inventories is claimed by exactly one entry and that no claim is stale. The
entries with no claims are behaviours no format string shows; they are checked
by the run-level rules (rules.py), the replay (validation/replay/) or the
2024 corpus check, and documented in docs/output_formats.md.
"""
import re
from collections import namedtuple

Delta = namedtuple("Delta", "id kind commits reason claims")
TRANSITIONS = (("v2023", "v2024"), ("v2024", "b2"), ("b2", "head"))


def claim_matches(claim, tag, stream, fmt):
    t, st_rx, fmt_rx = claim
    return t == tag and re.fullmatch(st_rx, stream) is not None and re.fullmatch(fmt_rx, fmt, re.S) is not None


def claims(delta, tag, stream, fmt):
    return any(claim_matches(c, tag, stream, fmt) for c in delta.claims)


def exact(tag, stream, *fmts):
    """Claims that name these formats, as spelled in the source, and nothing
    else: a format that changes is no longer claimed, and fails the
    completeness test until its delta is updated. Every claim on the b2>head
    transition is exact; v2023, v2024 and b2 are frozen files, so the claims on
    the two older transitions cannot absorb a future change."""
    return [(tag, re.escape(stream), re.escape(f)) for f in fmts]


PRE23 = "pre-git (between 2023-10-31 and 2024-03-04)"
PRE26 = "pre-git (between 2024-03 and 2026-05)"

DELTAS = [
    Delta("D01-HYPER-GANTT-OFF", "removed", PRE23,
          "hyper_gantt_id<N>.csv and hyper_gantt.m stopped being written: printganthyper_ was commented "
          "out, initprintfile_ no longer named the file and the three hyper .m writers went.",
          [("v2023>v2024", r"hyper_gantt\.(csv|m)", r".*")]),
    Delta("D02-ADAPT-LINES-2024", "breaking", PRE23,
          "the saCeSS adaptation lines lost 'new config: solver %s, ... size DE, F, CR, Mt' and became "
          "'new balance %lf, new size of refset %d, new ncounter %d'.",
          [("v2023>v2024", r"logfile", r".*ADAPTING THREAD.*")]),
    Delta("D03-COMBINE-OFF", "removed", PRE23,
          "the hyper-heuristic COMBINE_M ESS/DE lines went (printcombine_).",
          [("v2023>v2024", r"logfile", r".*COMBINE_M.*")]),
    Delta("D04-REFSET-DBLMAX", "breaking", PRE23,
          "printrefset_ wrote a DBL_MAX member as the word DBL_MAX; since 2024-03 it writes the number "
          "%lf makes of it.",
          [("v2023>v2024", r"logfile", r"\\t\\t DBL_MAX ")]),
    Delta("D05-M-NAME", "breaking", PRE23,
          "the convergence plot is convergence_id<N>.m (delete_substring strips .csv); in 2023 it was "
          "convergence_id<N>.csv.m. graphs_message still prints convergence_id*.csv.m.", []),
    Delta("D06-SEQ-DETRANSLATION", "regression", "pre-git (between 2024-03-04 B1 and 2024-03-19 P24)",
          "updateresultsess_ no longer detranslates the sequential best point: XSOLUTION, BEST SOLUTION "
          "and later /global/x of ScatterSearch and shade are in translated coordinates whenever "
          "log_scale meets a negative bound -- the Jul-Aug-2024 shade XSOLUTION already are. "
          "Fixed by natural coordinates (b16c038): no point is translated any more, so none needs "
          "detranslating.", []),
    Delta("D07-HYPER-GANTT-ON", "added", PRE26,
          "hyper_gantt_id<N>.csv is written again, header and rows (hyper, coshade); no hyper_gantt.m.",
          [("v2024>b2", r"hyper_gantt\.csv", r".*")]),
    Delta("D08-COMBINE-ON", "added", PRE26,
          "the COMBINE_M ESS/DE lines are written again (hyper, saCDE).",
          [("v2024>b2", r"logfile", r".*COMBINE_M.*")]),
    Delta("D09-SOLUTION-PER-IMPROVEMENT", "breaking", PRE26,
          "the worker logfiles lost their SOLUTION/XSOLUTION pair per improvement (the call in "
          "scattersearchfunctions.f90 is commented out); the pair is written once, by main_file.c, "
          "into logfile_id0 at the end of the run.", []),
    Delta("D10-SEQ-ESS-LOG", "breaking", PRE26,
          "sequential eSS: the 'ID[0] - Iteration:' logfile lines went, a debug 'CALL initprintfile(...)' "
          "stdout line went, and one clock read changed from cpu_time to SYSTEM_CLOCK (wall time).", []),
    Delta("D11-TYPEBENCH-NSTUCK", "breaking", PRE26 + "; present in the first commit 50726f6",
          "<typebench> systemBiology became systemBiology_AMIGO / systemBiology_PETAB and the -nstuck "
          "command-line option went: a 2024 input does not run unchanged.", []),
    Delta("D12-GANTT-INT-CONV", "value-fix", "b1b4da2",
          "printgant_/printganthyper_ convert their int code with %d instead of %ld: same text.",
          exact("b2>head", "gantt.csv",
                r'%.20lf,%d\n',
                r'%.20lf,%ld\n')
          + exact("b2>head", "hyper_gantt.csv",
                r'%.20lf,%d\n',
                r'%.20lf,%ld\n')),
    Delta("D13-ADAPT-DE-FIELDS", "breaking", "11d7242",
          "the three adaptation printers write the five DE parameters the Fortran always passed: "
          "' gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d' ends each line.",
          exact("b2>head", "logfile",
                r'\tID[%d] - ADAPTING THREAD -- new balance %lf, new size of refset %d, new ncounter %d - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n',
                r'\tID[%d] - ADAPTING THREAD -- new balance %lf, new size of refset %d, new ncounter %d - TIME[%lf]\n',
                r'\tID[%d] - SEND (DES)ADAPTING THREAD %d  -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n',
                r'\tID[%d] - SEND (DES)ADAPTING THREAD %d  -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] - TIME[%lf]\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d  -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [REJECT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d  -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [REJECT] - TIME[%lf]\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d [MAXEVALS&SEND=0] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d [MAXEVALS&SEND=0] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf]\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d [MAXEVALSx2] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d [MAXEVALSx2] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf]\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d [RECV>SEND] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf] gsolver=%d size_dim_de=%d de_f=%.17g de_cr=%.17g mt_str=%d\n',
                r'\tID[%d] - SEND ADAPTING THREAD %d [RECV>SEND] -- new balance %lf, new size of refset %d, new ncounter %d [best id %d] [ACCEPT] - TIME[%lf]\n')),
    Delta("D14-COSHADE-TELEMETRY", "added", "33f3e2f,36f79af (output layer); 747f960 (the method's own stdout lines)",
          "COSHADE ADAPT / SETTINGS / RECEPTION logfile lines, the 'COSHADE adapt:' stdout line, "
          "hyper_gantt rows for accepted adaptations, /settings and /reception in results.h5/json.",
          exact("b2>head", "logfile",
                r'\tID[%d] - COSHADE ADAPT worker %d action %d source %d accept %d config %d profile %d solvers %d/%d - TIME[%lf]\n',
                r'\tID[%d] - COSHADE RECEPTION lineage %d worst %d discard %d sent %d\n',
                r'\tID[%d] - COSHADE SETTINGS iter %d branch %d balance %.17g n2 %d n1 %d local_max_evals %d bound_rule %d solvers %d/%d profile %d config %d - TIME[%lf]\n')
          + exact("b2>head", "stdout",
                r'COSHADE adapt: worker=%d action=%d source=%d accept=%d config=%d\n')),
    Delta("D15-SOLVER-VERSION", "breaking", "2aef686",
          "init banner: '    Version solver : ' became '    Solver version : '.",
          exact("b2>head", "stdout",
                r'    Solver version : %s\n',
                r'    Version solver : %s\n')),
    Delta("D16-DEAD-SPANISH", "breaking", "2aef686",
          "the per-iteration verbose lines were translated (iteracion/best-coste -> iteration/best-cost); "
          "verboseiteration_ and verboseiterationfortran_ have no caller, so no run prints them.",
          exact("b2>head", "stdout",
                r'%d-iteracion %d best-coste %.10lf evals %.1ld -- TIME %.10lf s -- ftarget %.20lf\n\n',
                r'%d-iteracion %d best-coste %.20lf evals %ld -- TIME %lf s -- ftarget %.20lf\n\n',
                r'%d-iteration %d best-cost %.10lf evals %.1ld -- TIME %.10lf s -- ftarget %.20lf\n\n',
                r'%d-iteration %d best-cost %.20lf evals %ld -- TIME %lf s -- ftarget %.20lf\n\n')),
    Delta("D17-BANNER-LINES", "breaking", "8f65fbc",
          "bechmark_message prints an empty line after '* TYPE OF BENCKMARK ::' and after 'Number of "
          "parameters'; init_message prints the empty line after 'Local Solver' with its own printf (same "
          "text) and adds '    Num. Runs      : %d' when <n_run> > 1.",
          exact("b2>head", "stdout",
                r'    Local Solver   : %s\n',
                r'    Local Solver   : %s\n\n',
                r'    Local Solver   : none\n',
                r'    Local Solver   : none\n\n',
                r'    Num. Runs      : %d\n',
                r'    Number of parameters     : %d\n',
                r'    Number of parameters     : %d\n\n',
                r'* TYPE OF BENCKMARK :: %s\n',
                r'* TYPE OF BENCKMARK :: %s\n\n',
                r'\n')),
    Delta("D18-SUITE-HEADER", "added", "8f65fbc,5afa698",
          "the header printed before each run of a sweep (BBOB/NIST suites, p<fn>/run<NN>).",
          exact("b2>head", "stdout",
                r'====== %s f%02d (%d / %d) SUITE',
                r'====== MAX EVALS PER RUN : %.1lf\n',
                r'====== MAX TIME PER RUN  : %.0lf\n',
                r'====== VALUE TO REACH    : %.10lf\n',
                r'===========================================\n',
                r'===========================================\n\n',
                r'==================\n',
                r'\n===========================================\n')),
    Delta("D19-REFUSED-LINE", "added", "8f924e1,2402be2",
          "'EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations) : %ld' between EVALUATION FAILED "
          "and the f- line.",
          exact("b2>head", "stdout",
                r'EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations) : %ld\n')),
    Delta("D20-NO-EVALUABLE-POINT", "added", "59f59d1,5ac2317,c4844e1,e6762bf",
          "a run that evaluated nothing says so: RESULT lines, 'fbest: none', EVALUATION FAILED (this rank), "
          "ERROR[48] on stderr and exit code 48.",
          exact("b2>head", "stderr",
                r'%s\n')
          + exact("b2>head", "stdout",
                r'EVALUATION FAILED (this rank) : %ld\n',
                r'EVALUATIONS REFUSED BY THE BUDGET GUARD (time or evaluations, this rank) : %ld\n',
                r'\nRESULT                  : no evaluable point found (%ld evaluations failed on this rank, %ld refused by the time guard, none succeeded)\n',
                r'\nRESULT                  : no evaluable point found (%ld evaluations failed, %ld refused by the time guard, none succeeded)\n',
                r'f-%d DIM %d fbest: none -- numevals (%ld) -- iter %lf\n')),
    Delta("D21-STDERR-WARNINGS", "added", "99b196f,286ba05",
          "warnings on stderr where a plot or gantt file that cannot be opened or read used to end the "
          "run with exit(0)/exit(1).",
          exact("b2>head", "stderr",
                r'WARNING: cannot open %s for the MATLAB plot file; skipping it.\n(null)',
                r'WARNING: stopped reading %s early; the plot it feeds may be incomplete.\n',
                r'[WARN] printgant_: cannot open %s, skipping\nNULL')),
    Delta("D22-LS-AUDIT", "added", "08183b6,81c0eac",
          "LS_AUDIT=<prefix> writes <prefix>.rank<N>.csv, one row per local search; off by default.",
          exact("b2>head", "ls_audit.csv",
                r'%s,%d,%s,%.17g,%.17g,%d,%.6e,%d\n',
                r'bench,current_bench,solver,f_in,f_out,improved,rel_improv,ran\n')),
    Delta("D23-MAXTIME-ROW", "restored", "8f65fbc (added) / 0275fac (removed)",
          "from 2026-07-17 every rank >= 1 of a time-bounded run appended a last convergence row "
          "(maxtime, last BestFx, last N_evals), embedded in results.h5/json too; it is gone again, as in "
          "2024. The run's total time is /global/totaltime.", []),
    Delta("D24-BBOB-SUITE-VTR-LINES", "breaking", "8f65fbc",
          "bechmark_message prints no 'Value To Reach' lines for a *BBOB_suite benchmark.", []),
    Delta("D25-CLOSING-BANNER", "breaking", "fc96000",
          "fin == 3 without the target reached prints '[PROGRAM FINISHED] Stopped because a cooperating "
          "process finished.' instead of claiming the desired value was achieved.", []),
    Delta("D26-ESSM-VERSION-TEXT", "breaking", "cf3b58a",
          "the eSSm banner reads 'eSSm - eSS with multiple configurations; shares the stopping signal, "
          "migrates no solutions' (was '... multiple configuration and without communications'); shade "
          "and coshade get a topology line instead of an unassigned pointer (74c12b2).", []),
    Delta("D27-HEADERLESS-SLAVE-CSV", "regression", "99b196f (in), 936849d (out)",
          "binaries built between 2026-08-28 23:22 and 2026-08-29 11:58 wrote no CSV header on slave "
          "ranks; no pinned binary of the authors' build tree falls in that window.", []),
    Delta("D28-MERGED-RESULTS", "added", "cfd0276,407c522,12d389b,1ea8d53,5c813cd,62a7e6c,8e95500,63fdb90,32da06c",
          "results.h5 / results.json, the <detail_output>/<hdf5_output>/<json_output>/<logfile>/<seed> "
          "switches, the suite layout p<fn>/run<NN>; the master's convergence n_eval is -1 (64d7acf).", []),
    Delta("D29-ERRORS-EXIT-CODES", "breaking", "296beb8,cc39730,9483db3",
          "refusals print ERROR[nn] with fprintf (no ': Success'); ERROR[52] for an output directory that "
          "cannot be created, ERROR[45] for a run directory path too long.", []),
    Delta("D30-VALUE-FIXES", "value-fix",
          "6808907,9483db3,1ab82a8,a0001ae,3da5415,ac36d71,daa8907,94f5159,75baab7,e2700e0,2402be2,99b196f",
          "sequential time-to-VTR and AVERAGE ITERATIONS; a NaN no longer wins the global best; the final "
          "refinement; VTR stamping; EVALUATION FAILED counting; the budget guard on by default and "
          "<maxevaluation> counted over the evaluating ranks; /best/x detranslated.", []),
    Delta("D31-LOCAL-SOLVERS", "added", "70bf844",
          "results.h5 root attribute and results.json run.local_solvers: the roulette pair of <local_solvers> as "
          "the parser stores it (\"a,b\"; \"\" for a fixed <solver>). COSHADE's /settings rows name the two arms "
          "by their position in this pair.", []),
    Delta("D32-SIBLING-PLOT-HEADERLESS", "breaking", "286ba05",
          "hyper, saCDE and coshade: plot() starts the sibling <rundir>.m with rank 0's entry, which for a "
          "master is the run directory. b2 wrote the convergence() header and the prev_interpol helper, "
          "failed to read that directory and ended the run with exit(1) ('next_line: Is a directory'), so "
          "the file held only the header. 286ba05 skips the directory before anything is written: the run "
          "survives and the file holds the data, but not the header nor the helper it calls, so MATLAB "
          "cannot run it as written. Documented, not changed in this branch; a candidate fix is to write the "
          "header at the first entry that is a file.", []),
    Delta("D33-ANYTIME-RECORD", "added", "42b2e07 (record and hooks), 3c0a646 (writers)",
          "the anytime record (src/output/anytime.c): anytime_id<N>.csv per evaluating rank (time,n_eval,fx, "
          "one flushed line per new best, dropped with the detail files), /worker_N/anytime/{time,n_eval,fx} "
          "in results.h5 and workers[].anytime in results.json. Written outside output.c, so no format of the "
          "inventories changes; the file and the group are held by rules.py.", []),
    Delta("D34-SHADE-NP0", "added", "6f4ad7d",
          "HPCOPT_SHADE_NP0 (experimental): shade's initial population from the environment instead of its "
          "18*nvar rule. When it applies, 'NP0 = <n> (HPCOPT_SHADE_NP0)' on stdout (shade.f90) and in "
          "logfile_id0 (printshadenp0_), and the root attribute / run key shade_np0 in results.h5/json; an "
          "invalid value is ERROR[68] at setup. Unset, nothing is written that was not before.",
          exact("b2>head", "logfile", r'NP0 = %d (HPCOPT_SHADE_NP0)\n')),
    Delta("D35-LOG-SEARCH", "added", "feat/log-search (2026-10-20)",
          "results.h5 root attribute and results.json run.log_search (i32, 0/1): the input's <log_search>, 1 "
          "when ScatterSearch/shade searched the sampling space itself. "
          "Every x of the file stays natural; a log-variant run also prints '* LOG SEARCH ENABLED: ...' on "
          "stdout (method_lines.py), and its setup refusals ERROR[66]/[67] go to stderr.", []),
    Delta("D36-PLOT-SCALE-BY-DATA", "breaking", "fix/negative-cost-sequential (2026-10-23)",
          "convergence.m of the MPI methods (matlab_plot_file, end of run): each axis is decided by the values "
          "it shows, in the .m -- Y log only when every cost the plot draws is > 0 (plotted_fx: the best line "
          "and each rank's curve), X log only when every time it draws is (plotted_t). Both were log iff "
          "<vtr> > 0, which gave linear axes to the campaigns' <vtr> -1e100 and log ones to negative costs "
          "under a positive <vtr>; the combined set(gca, 'YScale', 'log','XScale', 'log', ...) line is gone.",
          exact("b2>head", "convergence.m",
                r'plotted_fx = [ linebest(:)',
                r'; p%d_%d(:)',
                r' ];\n',
                r'if (all(plotted_fx > 0))\n',
                r'plotted_t = [ timeline(:)',
                r'; x%d_%d(:)',
                r'if (all(plotted_t > 0))\n',
                r"set(gca, 'YScale', 'log');\n",
                r"set(gca, 'XScale', 'log');\n",
                r"set(gca, 'YScale', 'log','XScale', 'log','FontSize',12,'TickDir','out','Box','On',"
                r"'LineWidth',2.0);\n")),
    Delta("D37-VTR-BANNER-G", "breaking", "fix/negative-cost-sequential (2026-10-23)",
          "bechmark_message prints <vtr> and the benchmark's default target with %.17g (was %.10lf): the "
          "PEtab default -DBL_MIN read as -0.0000000000, and -1e100 or -DBL_MAX as a 100- to 309-digit "
          "integer. The PEtab library's default is -DBL_MAX from its next rebuild (parpe_benchmarks.c).",
          exact("b2>head", "stdout",
                r'    Value To Reach           : %.10lf\n',
                r'    [DEFAULT] Value To Reach : %.10lf\n\n',
                r'    Value To Reach           : %.17g\n',
                r'    [DEFAULT] Value To Reach : %.17g\n\n')),
    Delta("D38-PERCENTAGE-NO-ROW", "added", "fix/negative-cost-sequential (2026-10-23)",
          "percentage.m of a percentage.csv with its header alone (a rank that never migrated): one MATLAB "
          "comment line saying there is nothing to plot, and no plot. It was ' ];' with no 'porcent<N> = [' "
          "before it, after which every line of the .m read a porcent<N> nobody had set.",
          exact("b2>head", "percentage.m", r'%% porcent%d: no row in %s, nothing to plot\n')),
    Delta("D39-PERCENTAGE-ROWS", "value-fix", "1790c25",
          "percentage.m: every row of percentage.csv once, in order. b2 started each value at -1.0, the 'not "
          "read' mark, so it dropped a row whose BestFx or Percentage was exactly -1, and tested the values once "
          "more after the end of the file, so it wrote the last row twice. The same format strings; held by "
          "block 1ny and by the replay's digests (rule PERCENTAGE-ROWS).", []),
]
