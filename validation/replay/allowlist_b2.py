"""How the May-2026 output layer (b2) writes the same calls differently from this tree's.

Each rule rewrites ONE side for ONE documented change; compare_replays.py
applies them and then requires the two replays to be byte-identical, so a
difference no rule names fails. side: "b2", "head" or "both"; files: fnmatch
on the path relative to the fixture ("stdout.rank*" for the per-rank stdout);
action: "sub" (re.sub on each line; repl a string or a function of the match),
"drop" (delete the matching lines), "drop_next" (delete a matching line and the
line right after it when that line is exactly repl),
"drop_blank_after" (delete one empty line right after a matching line),
"drop_from" (delete the first matching line and every line after it; with
repl "blank_before", also one empty line right before it),
"skip_file" (leave the file out of the comparison on both sides);
fixtures: None, or the fixtures the rule is limited to. The ids name the
deltas of validation/manifest/deltas.py they implement.
"""
from collections import namedtuple

Rule = namedtuple("Rule", "id side files action pattern repl fixtures commit kind reason")


def _vtr_as_head(m):
    """b2's %.10lf target read back and printed as head prints it (%.17g): the
    same double from the same call. A value %.10lf rounded away (|v| < 5e-11)
    does not come back, and its line still differs."""
    return m.group(1) + ("%.17g" % float(m.group(2)))

RULES = [
    Rule("SOLVER-VERSION", "b2", "stdout.rank*", "sub", r"^    Version solver : ", "    Solver version : ", None,
         "2aef686", "breaking", "D15: 'Version solver' -> 'Solver version'"),
    Rule("BENCH-TYPE-BLANK", "head", "stdout.rank*", "drop_blank_after", r"^\* TYPE OF BENCKMARK :: .*$", None, None,
         "8f65fbc", "breaking", "D17: an empty line after the benchmark type"),
    Rule("BENCH-NPARAM-BLANK", "head", "stdout.rank*", "drop_blank_after", r"^    Number of parameters     : -?\d+$",
         None, None, "8f65fbc", "breaking", "D17: an empty line after the number of parameters"),
    Rule("REFUSED-LINE", "head", "stdout.rank*", "drop",
         r"^EVALUATIONS REFUSED BY THE BUDGET GUARD \(time or evaluations\) : -?\d+$", None, None,
         "8f924e1,2402be2", "added", "D19: the budget-guard count"),
    Rule("ADAPT-DE-FIELDS", "head", "logfile_id*", "sub",
         r" gsolver=-?\d+ size_dim_de=-?\d+ de_f=\S+ de_cr=\S+ mt_str=-?\d+$", "", None,
         "11d7242", "breaking", "D13: the five DE parameters at the end of the adaptation lines"),
    Rule("COSHADE-LOG", "head", "logfile_id*", "drop", r"^\tID\[\d+\] - COSHADE (ADAPT|SETTINGS|RECEPTION) ",
         None, None, "33f3e2f", "added", "D14: COSHADE telemetry lines (no printcoshade*_ in b2)"),
    Rule("COSHADE-STDOUT", "head", "stdout.rank*", "drop", r"^COSHADE adapt: worker=", None, None,
         "33f3e2f", "added", "D14: the COSHADE decision line"),
    Rule("COSHADE-HYPER-ROWS", "head", "hyper_gantt_id*.csv", "drop", r"^-?\d+\.\d{20},-?\d+$", None, ("coshade3",),
         "33f3e2f", "added", "D14: accepted COSHADE adaptations write a hyper_gantt row through printcoshadeadapt_"),
    Rule("SEQ-VTR-TIME", "both", "stdout.rank*", "sub", r"(TOTAL TIME TO REACH VTR : |time VTR -> )-?\d+\.\d{6}",
         r"\1<T>", ("ess_seq",), "6808907", "value-fix",
         "D30: b2 truncated the sequential time-to-VTR to whole seconds; head prints the real time"),
    Rule("SEQ-VTR-NOT-REACHED", "both", "stdout.rank*", "sub",
         r"(TOTAL TIME TO REACH VTR : |time VTR -> )(?:-2147483648\.000000|not reach)", r"\1<not reached>",
         ("shade_seq",), "6808907", "value-fix",
         "D30: b2 cast the sequential time-to-VTR to int, so a VTR never reached (DBL_MAX) printed as "
         "-2147483648.000000; head prints 'not reach'"),
    # hyper and coshade: rank 0 is a master, and its "convergence file" is the
    # run directory itself. b2's plot() wrote the plot's convergence() header,
    # read that directory and ended the run with exit(1) ("next_line: Is a
    # directory"); 286ba05 made head skip the entry. Everything plot() and
    # graphs_message write is out of scope for these two fixtures; all that the
    # run wrote before plot() is still compared.
    Rule("PLOT-EISDIR-EXIT", "both", "<ROOT>.m", "skip_file", None, None, ("hyper3", "coshade3"),
         "286ba05", "value-fix",
         "D21: b2 stopped in plot() after the convergence() header; head writes the whole plot, "
         "without that header (D32)"),
    Rule("PLOT-EISDIR-GANTT", "both", "gantt.m", "skip_file", None, None, ("hyper3", "coshade3"),
         "286ba05", "value-fix", "D21: written by plot() after the point where b2 exited"),
    Rule("PLOT-EISDIR-GRAPHS", "head", "stdout.rank*", "drop_from", r"^\*{12} GRAPHS GENERATED", "blank_before",
         ("hyper3", "coshade3"), "286ba05", "value-fix",
         "D21: graphs_message (whose banner opens with an empty line) runs after plot(), which b2 did not survive"),
    # 2026-10-23, fix/negative-cost-sequential
    Rule("VTR-BANNER-G", "b2", "stdout.rank*", "sub",
         r"^(    Value To Reach           : |    \[DEFAULT\] Value To Reach : )(-?\d+\.\d{10})$", _vtr_as_head, None,
         "74dcf04", "breaking",
         "D37: bechmark_message prints the targets with %.17g (b2: %.10lf, -1e30 as a 31-digit integer)"),
    Rule("PLOT-SCALE-STYLE", "both", "convergence_id*.m", "drop",
         r"^set\(gca,( 'YScale', 'log','XScale', 'log',)?'FontSize',12,'TickDir','out','Box','On','LineWidth',"
         r"2\.0\);$", None, None, "c8073b3,d960f7f", "breaking",
         "D36: the axes' line -- b2's, log on both axes iff <vtr> > 0, and head's style line"),
    Rule("PLOT-SCALE-DATA", "head", "convergence_id*.m", "drop",
         r"^(plotted_fx = \[ linebest\(:\)|plotted_t = \[ timeline\(:\)|if \(all\(plotted_(fx|t) > 0\)\)$)", None,
         None, "c8073b3,d960f7f", "breaking",
         "D36: head collects the plotted costs and times and tests them in the .m"),
    Rule("PLOT-SCALE-AXIS", "head", "convergence_id*.m", "drop_next", r"^set\(gca, '[XY]Scale', 'log'\);$", "end",
         None, "c8073b3,d960f7f", "breaking",
         "D36: each axis log only when its own plotted values are all > 0 (an if per axis)"),
    Rule("PERCENTAGE-ROWS", "both", "percentage_id*.m", "skip_file", None, None, None,
         "1790c25,16cc123", "value-fix",
         "D39, D38: b2 wrote the last row twice and dropped a row whose value was -1, and for a CSV with no "
         "row a bare ' ];'; head writes each row once (one comment for no row) -- pinned by head.sha256 and "
         "block 1ny"),
]

# replays of b2 that exit nonzero, and why: (fixture, exit code) -> commit
EXIT_OK = {
    ("hyper3", 1): "286ba05",
    ("coshade3", 1): "286ba05",
}

# replay notes of the b2 side that are expected, with the commit that explains them
NOTES_OK = {
    ("ABSENT", "printcoshadeadapt_"): "33f3e2f",
    ("ABSENT", "printcoshadesettings_"): "33f3e2f",
    ("ABSENT", "printcoshadereception_"): "33f3e2f",
    ("ABSENT", "suite_run_header"): "8f65fbc,5afa698",
    ("ABSENT", "output_skipped_reset"): "e6762bf",
    ("ABSENT", "noevaluablepointabort_"): "59f59d1,5ac2317,c4844e1",
    ("UNCONSUMED-V", "ls_budget_skipped_count"): "8f924e1",
    ("RESULT-DIFF", "time_vtr_value"): "6808907",
}
