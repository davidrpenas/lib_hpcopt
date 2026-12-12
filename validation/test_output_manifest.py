#!/usr/bin/env python3
"""Unit tests of the output manifest (validation/manifest/, check_output_manifest.py).

Plain python, no pytest: block 1om runs it in the gate environment. Each test
prints ok/FAIL; the exit status is the verdict.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)

from manifest import deltas, extract_formats, fmtregex, rules  # noqa: E402

FAILS = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


def load_set(version):
    return set((s, f) for s, _fn, f in rules.load_tsv(version))


def test_head_inventory_is_the_source():
    """formats_head.tsv is what src/output/output.c says today: a format that
    changes in the source without the inventory (and so without a delta)
    being updated fails here."""
    fresh = set(extract_formats.extract(os.path.join(ROOT, "src", "output", "output.c")))
    committed = set(rules.load_tsv("head"))
    ok(fresh == committed, "formats_head.tsv == extract(src/output/output.c) "
       "(%d only in the source, %d only in the inventory)"
       % (len(fresh - committed), len(committed - fresh)))


def test_every_difference_has_a_delta():
    for a, b in deltas.TRANSITIONS:
        sa, sb = load_set(a), load_set(b)
        tag = "%s>%s" % (a, b)
        diff = [("-",) + x for x in sorted(sa - sb)] + [("+",) + x for x in sorted(sb - sa)]
        unclaimed, multi = [], []
        for sign, st, fmt in diff:
            hits = [d.id for d in deltas.DELTAS if deltas.claims(d, tag, st, fmt)]
            if not hits:
                unclaimed.append("%s [%s] %s" % (sign, st, fmt[:80]))
            elif len(hits) > 1:
                multi.append("%s [%s] %s -> %s" % (sign, st, fmt[:60], ",".join(hits)))
        ok(not unclaimed, "%s: every format difference is claimed by a delta (%d unclaimed%s)"
           % (tag, len(unclaimed), (": " + unclaimed[0]) if unclaimed else ""))
        ok(not multi, "%s: no difference is claimed twice (%s)" % (tag, multi[0] if multi else "none"))
        for d in deltas.DELTAS:
            for (t, st_rx, fmt_rx) in d.claims:
                if t != tag:
                    continue
                used = any(deltas.claim_matches((t, st_rx, fmt_rx), tag, st, fmt) for _s, st, fmt in diff)
                ok(used, "%s: claim %s/%s of %s matches a real difference" % (tag, st_rx, fmt_rx[:40], d.id))


def test_fmt_to_regex():
    rx = re.compile("^" + fmtregex.fmt_to_regex(fmtregex.c_unescape(
        r"ID[%d] - Iteration: %d NFunEvals: %ld Bestf: %lf CURRENT TIME: %lf s")) + "$")
    ok(rx.match("ID[1] - Iteration: 7 NFunEvals: 288 Bestf: 79.480000 CURRENT TIME: 0.010000 s") is not None,
       "%d/%ld/%lf become numbers of the right shape")
    ok(rx.match("ID[1] - Iteration: 7 NFunEvals: 288 Bestf: 79.48 CURRENT TIME: 0.010000 s") is None,
       "%lf demands its six decimals")
    rx = re.compile("^" + fmtregex.fmt_to_regex("%.20lf,%.20lf,%ld,0,0") + "$")
    ok(rx.match("0.00049080100000000002,98.83702135122437937298,105,0,0") is not None, "%.20lf has 20 decimals")
    ok(rx.match("1.0,98.83702135122437937298,105,0,0") is None, "and not 1")
    m = fmtregex.LineMatcher([r"XSOLUTION ", r"%0.15f, ", r"%0.15f", r"\n"])
    ok(m("XSOLUTION 1.500000000000000, -2.250000000000000, 0.125000000000000"),
       "a line built from several fprintf calls is matched piece by piece")
    ok(not m("XSOLUTION 1.5, 2"), "and a wrong number of decimals is not")


def test_method_lines_table():
    """The stdout lines output.c does not write live in ONE table,
    manifest/method_lines.py, each with the source that prints it: a branch
    that adds a method line adds a row there and touches no checker logic."""
    from manifest import method_lines
    ok(len(method_lines.METHOD_STDOUT) > 0
       and all(isinstance(rx, str) and isinstance(src, str) and src.strip()
               for rx, src in method_lines.METHOD_STDOUT),
       "every method-side pattern names the source that prints it")
    for rx, _src in method_lines.METHOD_STDOUT:
        re.compile(rx)
    m = rules.stdout_matcher("head")
    ok(m(" LPSR: population reduced from 180 to 120"), "a method line from the table is accepted")
    ok(m("    Solver version : saCeSS - SELF-ADAPTED ASYNCHONOUS COOPERATIVE eSS"),
       "an output.c banner line is accepted")
    ok(not m("A LINE NOBODY PRINTS 42"), "a line nobody prints is refused")
    ok(m("local search skipped: run time budget spent (remaining 0.00 s)"),
       "the line of the local search's budget guard is accepted (localsolvers.c)")
    ok(m("  [PROGRAM FINISHED] Maximum computation time achieved."),
       "a closing banner right-justified by its Fortran A-format is accepted")
    ok(m("  Stop local solver. Output Fx:*************************"),
       "a local-solver value that overflows its F25.10 field (25 asterisks) is accepted")
    ok(m("  Call to local solver. Input Fx:            79.4800000000"),
       "the local-solver input line, F25.10, is accepted")
    ok(not m("  Stop local solver. Output Fx: 79.48"),
       "but not a value the F25.10 edit descriptor cannot have written")


C_CALL_RE = re.compile(r'\b(fprintf|snprintf|sprintf|sampling_fatal)\s*\(')
C_LIT_RE = re.compile(r'"((?:[^"\\]|\\.)*)"')


def c_call_formats(path):
    """(callee, text) of every fprintf/snprintf/sprintf/sampling_fatal call of a C
    file whose argument list holds a string literal: the first literal and the
    ones adjacent to it, joined as the compiler joins them, escapes decoded,
    comments skipped. A definition or a call with no literal of its own is
    skipped (a ';' or a '{' comes first)."""
    text = extract_formats.strip_comments(open(path, encoding="latin-1").read())
    out = []
    for c in C_CALL_RE.finditer(text):
        lit = C_LIT_RE.search(text, c.end())
        if lit is None or ";" in text[c.end():lit.start()] or "{" in text[c.end():lit.start()]:
            continue
        parts, j = [lit.group(1)], lit.end()
        while True:
            k = j
            while k < len(text) and text[k] in " \t\r\n":
                k += 1
            nxt = C_LIT_RE.match(text, k)
            if nxt is None:
                break
            parts.append(nxt.group(1))
            j = nxt.end()
        out.append((c.group(1), "".join(parts).encode("latin-1").decode("unicode_escape")))
    return out


def test_method_stderr_lines():
    """The stderr lines of natural coordinates -- the log-scale fallback warning,
    ERROR[61] of the sampling space and ERROR[60] of the box checker, each with
    the line that names the variable -- are rows of METHOD_STDERR. Every message
    is rendered here from the format strings read out of sampling_space.c,
    evaluationinterface.c and def_errors.h, so a reworded message fails this test
    instead of leaving a stale row."""
    from manifest import method_lines
    rows = method_lines.METHOD_STDERR
    ok(len(rows) > 0 and all(isinstance(rx, str) and isinstance(src, str) and src.strip()
                             for rx, src in rows),
       "every method-side stderr pattern names the source that prints it")
    named = sorted(set(re.findall(r"[\w/]+\.(?:c|h|f90)\b", " ".join(src for _rx, src in rows))))
    gone = [n for n in named if not any(os.path.exists(os.path.join(ROOT, top, n))
                                        for top in ("src", "include"))]
    ok(named and not gone, "every source the stderr rows name exists (%s)"
       % (", ".join(gone) if gone else ", ".join(named)))
    pats = [re.compile(rx) for rx in method_lines.stderr_patterns()]

    def m(line):
        return any(p.match(line) for p in pats)

    errs = {}
    for line in open(os.path.join(ROOT, "include", "error", "def_errors.h"), encoding="latin-1"):
        d = re.match(r'#define (error6[01678]) "((?:[^"\\]|\\.)*)"\s*$', line)
        if d:
            errs[d.group(1)] = d.group(2).encode("latin-1").decode("unicode_escape")
    ok(sorted(errs) == ["error60", "error61", "error66", "error67", "error68"],
       "def_errors.h defines error60, error61, error66, error67 and error68 (%s)" % sorted(errs))
    ss = c_call_formats(os.path.join(ROOT, "src", "method_module", "sampling_space.c"))
    sh = c_call_formats(os.path.join(ROOT, "include", "method_module", "sampling_space.h"))
    ev = c_call_formats(os.path.join(ROOT, "src", "method_module", "evaluationinterface.c"))
    np0 = c_call_formats(os.path.join(ROOT, "src", "method_module", "shade_np0.c"))

    def one(calls, start, where):
        hits = [t for _c, t in calls if t.startswith(start)]
        ok(len(hits) == 1, "%s has one format starting %r (%d)" % (where, start, len(hits)))
        return hits[0] if len(hits) == 1 else None

    msgs = []
    head = one(ss, "WARNING: log_scale:", "sampling_space.c")
    piece = one(ss, "%s x[%d] in [", "sampling_space.c")
    more = one(ss, "; and %d more", "sampling_space.c")
    warn = None
    if head and piece and more:
        # five named and two more, the most the message names, a %.6g of each kind
        warn = (head % 7 + piece % ("", 3, -1e24, 5.0) + piece % (",", 9, -1.5e-07, 0.5)
                + piece % (",", 10, -1e25, 120.0) + piece % (",", 11, -3.0, 1e-07)
                + piece % (",", 12, -1e24, 1.0) + more % 2)
        msgs.append(("the log-scale fallback warning", warn))      # fprintf(stderr, "%s\n", msg)
    fatal = one(ss, "%s\n*\t%s\n", "sampling_space.c (sampling_fatal)")
    whats = [t for c, t in ss if c == "sampling_fatal"]
    bound = one(ss, "%d variable(s) have a bound that is not finite", "sampling_space.c")
    size = one(ss, "%s: the sampling space is %s", "sampling_space.c")
    if bound:
        whats += [bound % (2, 4, float("-inf"), 3.0), bound % (1, 0, 0.0, float("nan"))]
    if size:
        whats += [size % ("hpcopt_sampling_box", "missing", 10, -1),
                  size % ("hpcopt_sampling_to_method", "of another size", 10, 12)]
    ok(len(whats) == 7, "ERROR[61] has seven details to say: three literal, four rendered (%d)" % len(whats))
    if fatal and "error61" in errs:
        for w in whats:
            msgs.append(("ERROR[61] (%s...)" % w[:28], fatal % (errs["error61"], w)))
    # the output map's own refusal, inline in sampling_space.h (the output layer's replay builds link no
    # sampling_space.c): the same headline and the same shape of detail line
    outsize = one(sh, "%s\n*\thpcopt_sampling_output_point: the sampling space is of another size",
                  "sampling_space.h (hpcopt_sampling_output_point)")
    if outsize and "error61" in errs:
        msgs.append(("ERROR[61] of the output map", outsize % (errs["error61"], 7, 5)))
    box = one(ev, "%s\n*\tHPCOPT_CHECK_BOX: method %s, site %s,", "evaluationinterface.c (hpcopt_check_box)")
    mapped = one(ss, "%s\n*\tHPCOPT_CHECK_BOX: method %s, site %s, rank %d",
                 "sampling_space.c (sampling_check_point)")
    if box and "error60" in errs:
        msgs.append(("ERROR[60] of an evaluation", box % (errs["error60"], "saCeSS",
                     "call_local_solver (start point of dhc)", 2, 1, 10, 3, float("nan"), -5.0, 5.0)))
    if mapped and "error60" in errs:
        msgs.append(("ERROR[60] of a generated point", mapped % (errs["error60"], "coshade",
                     "hpcopt_sampling_to_method (a generated point, mapped to natural)", 1, 1, 10, 7,
                     1.0000000000000002, 0.0, 1.0)))
        msgs.append(("ERROR[60] of a draw the log variant keeps", mapped % (errs["error60"], "shade",
                     "hpcopt_sampling_to_method (a generated point, kept in the sampling space)", 0, 2, 116, 0,
                     0.5, -4.7330, -0.1278)))
    # <log_search>'s setup refusals: the headline, then the cause hpcopt_log_search_refusal wrote.
    refuse = one(ss, "%s\n*\tlog_search: %s\n", "sampling_space.c (log_search_refuse)")
    w_method = one(ss, "<log_search> 1 is for the methods ScatterSearch and shade", "sampling_space.c")
    w_scale = one(ss, "<log_search> 1 needs <log_scale> 1", "sampling_space.c")
    w_int = one(ss, "<log_search> 1 cannot search the integer", "sampling_space.c")
    w_ls = one(ss, "<log_search> 1 runs the local search in the method's coordinates", "sampling_space.c")
    if refuse and "error66" in errs and "error67" in errs and w_method and w_scale and w_int and w_ls:
        msgs.append(("ERROR[66], the method", refuse % (errs["error66"], w_method % "saCeSS")))
        msgs.append(("ERROR[66], <log_scale>", refuse % (errs["error66"], w_scale % 0)))
        msgs.append(("ERROR[66], integer variables", refuse % (errs["error66"], w_int % (3, 0))))
        # the accepted solvers are listed from sampling_space.c's own list: one name, two, and the fourteen it
        # holds since 2026-12-05 (every local solver of the input's list, fidesc and fidesc.gn included); the
        # refused name is one off that list, which only a solver added to the input without a log-variant
        # wrapper could be
        listed = ("dhc, nl2sol.dn2gb, nl2sol.dn2fb, misqp, nlopt.SBPLX, nlopt.BOBYQA, nlopt.PRAXIS, nlopt.LBFGS, "
                  "nlopt.VAR1, cmaes, fides, fides.gn, fidesc and fidesc.gn")
        for names, slot, name in (("dhc", "<solver>", "ipopt"), ("dhc and fides", "<finish>", "ipopt"),
                                  (listed, "<local_solvers>", "ipopt")):
            msgs.append(("ERROR[67], %s" % slot, refuse % (errs["error67"], w_ls % (names, slot, name))))
    bad_np0 = one(np0, "%s\n*\tHPCOPT_SHADE_NP0=", "shade_np0.c (hpcopt_shade_np0_refresh)")
    if bad_np0 and "error68" in errs:
        for value in ("abc", "0", "1e2", "-5", "x" * 40):
            msgs.append(("ERROR[68] (HPCOPT_SHADE_NP0=%s)" % value[:6],
                         bad_np0 % (errs["error68"], value, 4, 1000000000)))
    for what, text in msgs:
        lines = text[:-1].split("\n") if text.endswith("\n") else text.split("\n")
        bad = [l for l in lines if not m(l)]
        ok(not bad, "%s: its %d stderr line(s) are rows of METHOD_STDERR%s"
           % (what, len(lines), (" -- not %r" % bad[0]) if bad else ""))
    ok(not m("*\tERROR[62]: the sampling space of the problem cannot be built, or is missing or of the "
             "wrong size."), "an ERROR line of another number is refused")
    if head:
        ok(not m(head % 7), "the fallback warning without the variables it names is refused")
    if warn:
        ok(not m(warn.replace("linearly", "uniformly")), "a reworded fallback warning is refused")
    ok(not m(" LPSR: population reduced from 180 to 120"), "a method stdout line is not a stderr row")


FLATM = ("x1_1 = [  0.00052376400000000002  0.02788623000000000143  ];\n"
         "mi1_1 = [  0  0  ];\n"
         "p1_1 = [  98.83702135122437937298  79.48000000000000397904  ];\n"
         "timeline = xx_RUN1;\n"
         "stairs(timeline,linebest,'-r','LineWidth',2,'Markersize',4); hold on;\n"
         "hleg1 = legend('minimum value in all runs', 'slave runs');\n\nend")


def test_sibling_plot_shape():
    """hyper, saCDE and coshade write their convergence plot NEXT TO the run
    directory, and that file is a flat script -- data lines first, no
    convergence() function header -- unlike the convergence_id<N>.m inside it."""
    _inside, sibling = rules.expected_files("head", "coshade", 3, 1, 1, 1, 1, 0)
    ok(sibling == {".m": "convergence_flat_m"}, "the sibling plot has a kind of its own (%r)" % sibling)
    ok(rules.m_problems("convergence_flat_m", FLATM) == [], "a flat sibling plot passes its own check")
    ok(rules.m_problems("convergence_m", FLATM) != [], "and is not taken for a convergence() function file")
    ok(rules.m_problems("convergence_flat_m", CONVM) != [], "a convergence() function file is not a flat plot")


def test_percentage_plot_without_rows():
    """A percentage CSV with no row -- the master recorded no migration in a short
    run, as BBOB f5 at 1 s sometimes does, with the reference binary of 2026-10-20
    too -- gives a plot whose first line is ' ];': matlab_plot_file_porcentage
    writes the closing bracket and the plot commands with no data line."""
    empty = " ];\n\ntime0 = porcent0(:,1)';\nfx0 = porcent0(:,2)';\n"
    ok(rules.m_problems("percentage_m", empty) == [], "a percentage plot with no row passes")
    ok(rules.m_problems("percentage_m", PERCM) == [], "and one with rows")
    ok(rules.m_problems("percentage_m", "x1 = [ 1 ];\n") != [], "anything else still fails")


def write(path, text):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(text)


CONV = ("Time,BestFx,N_evals,N_Call_Local_solver,N_Migration\n"
        "0.00049080100000000002,98.83702135122437937298,105,0,0\n"
        "0.01770529500000000284,79.48000000000001818989,2426,0,0\n")
GANTT = "Time,State\n0.00049080100000000002,1\n0.01770529500000000284,3\n"
HYPER = "Time,Metaheuristic\n"
PERC = "Time,BestFx,Percentage\n0.01145474999999999965,79.480000,0.000000\n"
LOG1 = ("\n+++ID[1] --- INIT ITERATION 1 - CURRENT TIME: 0.001000 s\n"
        "ID[1] - Iteration: 1 NFunEvals: 288 Bestf: 79.480000 CURRENT TIME: 0.010000 s\n"
        "\tID[1] - REFSET FVAL - Content of the Refset in the end of iteration 1 - CURRENT TIME 0.011000 s: \n"
        "\t\t 79.480000 \t\t 80.000000 \n")
LOG0 = ("SOLUTION[0] - fx = 79.480000000000004\n"
        "XSOLUTION 1.500000000000000, -2.250000000000000\n")
CONVM = ("function [ timeline linebest ] = convergence()\n"
         "x1_1 = [  0.00049080100000000002  ];\n"
         "p1_1 = [  98.83702135122437937298  ];\n"
         "stairs(timeline,linebest,'-r','LineWidth',2,'Markersize',4); hold on;\n\nend")
GANTTM = "clear all;\nclose all;\n\ndata = [ 0.000491 ];\nh = barh(slots,'stacked');\n"
PERCM = "porcent0 = [ 0.011455 79.480000 0.000000 ; ];\n"
ANYT = "time,n_eval,fx\n0.00085873901844024658,1,267.14325776525658\n0.0017315801233053207,2,196.8\n3,15,-1.5\n"


def synthetic_sacess(d):
    """A minimal but complete head saCeSS run directory of 3 ranks, detail 1."""
    for r in (1, 2):
        write(os.path.join(d, "convergence_id%d.csv" % r), CONV)
        write(os.path.join(d, "anytime_id%d.csv" % r), ANYT)
    for r in (0, 1, 2):
        write(os.path.join(d, "gantt_id%d.csv" % r), GANTT)
        write(os.path.join(d, "hyper_gantt_id%d.csv" % r), HYPER)
    write(os.path.join(d, "logfile_id0"), LOG0)
    write(os.path.join(d, "logfile_id1"), LOG1)
    write(os.path.join(d, "logfile_id2"), LOG1.replace("ID[1]", "ID[2]"))
    write(os.path.join(d, "percentage_id0.csv"), PERC)
    write(os.path.join(d, "convergence_id1.m"), CONVM)
    write(os.path.join(d, "percentage_id0.m"), PERCM)
    write(os.path.join(d, "gantt.m"), GANTTM)


def run_checker(d, *extra):
    cmd = [sys.executable, os.path.join(HERE, "check_output_manifest.py"), d] + list(extra)
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def test_checker_synthetic():
    base = tempfile.mkdtemp()
    try:
        d = os.path.join(base, "out")
        synthetic_sacess(d)
        args = ["--version", "head", "--method", "saCeSS", "--nproc", "3", "--detail", "1",
                "--hdf5", "0", "--json", "0", "--logfile", "1", "--verbose", "0"]
        rc, out = run_checker(d, *args)
        ok(rc == 0, "a complete saCeSS directory passes (%s)" % out.strip().splitlines()[-1:])
        os.remove(os.path.join(d, "gantt.m"))
        rc, out = run_checker(d, *args)
        ok(rc == 1 and "missing gantt.m" in out, "a missing gantt.m is reported")
        write(os.path.join(d, "gantt.m"), GANTTM)
        write(os.path.join(d, "stray.csv"), "x\n")
        rc, out = run_checker(d, *args)
        ok(rc == 1 and "unexpected stray.csv" in out, "a file no version writes is reported")
        os.remove(os.path.join(d, "stray.csv"))
        write(os.path.join(d, "gantt_id1.csv"), "Time,Status\n")
        rc, out = run_checker(d, *args)
        ok(rc == 1 and "header" in out, "a wrong CSV header is reported")
        write(os.path.join(d, "gantt_id1.csv"), GANTT)
        write(os.path.join(d, "logfile_id1"), LOG1 + "ID[1] - SOMETHING NEW 3\n")
        rc, out = run_checker(d, *args)
        ok(rc == 1 and "logfile_id1" in out, "a logfile line no format produces is reported")
        write(os.path.join(d, "logfile_id1"), LOG1)
        write(os.path.join(d, "convergence_id2.csv"),
              CONV + "2.00000000000000000000,79.48000000000001818989,2426,0,0\n")
        rc, out = run_checker(d, *(args + ["--maxtime", "2"]))
        ok(rc == 1 and "maxtime extension" in out,
           "the extra maxtime row (Time == maxtime, BestFx and N_evals repeated) is reported")
        rc, out = run_checker(d, *args)
        ok(rc == 0, "the same file passes when the run was not time-bounded (no --maxtime)")
    finally:
        shutil.rmtree(base)


def test_expected_files_rules():
    inside, sibling = rules.expected_files("head", "ScatterSearch", 1, 1, 1, 1, 1, 0)
    ok(set(inside) == {"results.h5", "results.json", "anytime_id0.csv"} and not sibling,
       "sequential eSS at <verbose>0 writes no detail file but the anytime record's, and the merged results")
    inside, _ = rules.expected_files("head", "saCeSS", 3, 1, 0, 0, 1, 0)
    ok("anytime_id1.csv" in inside and "anytime_id2.csv" in inside and "anytime_id0.csv" not in inside,
       "saCeSS: every worker writes its anytime record, the master (which evaluates nothing) none")
    inside, _ = rules.expected_files("head", "coshade", 3, 1, 0, 0, 1, 0)
    ok(all("anytime_id%d.csv" % r in inside for r in (0, 1, 2)),
       "coshade: the master evaluates its probes, so it has a record too")
    inside, _ = rules.expected_files("head", "shade", 1, 0, 1, 0, 1, 1)
    ok("anytime_id0.csv" not in inside, "<detail_output>0 with a merged format drops the anytime file too")
    inside, _ = rules.expected_files("v2024", "shade", 1, 1, 0, 0, 1, 1)
    ok(not any(n.startswith("anytime") for n in inside), "no layer before head writes an anytime file")
    inside, sibling = rules.expected_files("head", "hyper", 3, 1, 0, 0, 1, 0)
    ok(".m" in sibling and not any(n.startswith("convergence_id0") for n in inside),
       "hyper: rank 0 writes no convergence file and the plot goes NEXT to the run directory")
    inside, _ = rules.expected_files("head", "saCeSS", 3, 0, 1, 1, 1, 0)
    ok(set(inside) == {"results.h5", "results.json"}, "<detail_output>0 with both merged formats keeps only them")
    inside, _ = rules.expected_files("head", "eSSm", 3, 1, 0, 0, 0, 0)
    ok(not any(n.startswith("logfile_id") for n in inside), "<logfile>0 drops every logfile_id<N>")
    inside, _ = rules.expected_files("v2023", "saCeSS", 12, 1, 0, 0, 1, 0)
    ok("convergence_id1.csv.m" in inside and "hyper_gantt.m" in inside,
       "the 2023 layer named the plot convergence_id1.csv.m and wrote hyper_gantt.m")


def test_anytime_file_rules():
    """anytime_id<N>.csv: its header, a finite %.17g time and fx and an integer
    n_eval per row, and the rows a record -- fx strictly decreasing, time and
    n_eval non-decreasing, time >= 0."""
    base = tempfile.mkdtemp()
    try:
        p = os.path.join(base, "anytime_id0.csv")
        cases = [
            (ANYT, True, "a record passes"),
            ("time,n_eval,fx\n0.5,1,5\n", True, "a single row passes"),
            ("time,n_eval,fx\n1.25e-05,1,5e+300\n2,3,-7.5e-310\n", True, "exponents pass"),
            ("time,n_eval,fx\n", False, "a header with no row is not what the module writes"),
            ("time,neval,fx\n0.5,1,5\n", False, "a wrong header fails"),
            ("time,n_eval,fx\n0.5,1,5\n0.7,2,5\n", False, "a tie is not a row"),
            ("time,n_eval,fx\n0.5,1,5\n0.7,2,6\n", False, "a worse value is not a row"),
            ("time,n_eval,fx\n0.5,3,5\n0.7,2,4\n", False, "n_eval going back fails"),
            ("time,n_eval,fx\n0.5,1,5\n0.4,2,4\n", False, "time going back fails"),
            ("time,n_eval,fx\n-0.5,1,5\n", False, "a time before the start fails"),
            ("time,n_eval,fx\n0.5,1,nan\n", False, "a NaN is never a row"),
            ("time,n_eval,fx\n0.5,1,inf\n", False, "an infinity is never a row"),
        ]
        for text, good, what in cases:
            write(p, text)
            probs = rules.csv_problems(p, "anytime")
            ok((not probs) == good, "anytime file: %s (%s)" % (what, probs[:1]))
    finally:
        shutil.rmtree(base)


def test_2024_excerpts():
    fx = os.path.join(HERE, "fixtures", "output_2024")
    if not os.path.isdir(fx):
        # Not in the public snapshot (runs on problems it does not carry either):
        # the rule of run_all_tests.sh's skip_component -- a SKIP line and a log
        # entry, or a FAIL when HPCOPT_SUITE_REQUIRE_ALL=1.
        if os.environ.get("HPCOPT_SUITE_REQUIRE_ALL") == "1":
            ok(False, "2024 output fixtures not in this tree (%s is missing), and HPCOPT_SUITE_REQUIRE_ALL=1" % fx)
            return
        print("SKIP: 2024 output fixtures not in this tree")
        if os.environ.get("HPCOPT_SUITE_SKIPS"):
            with open(os.environ["HPCOPT_SUITE_SKIPS"], "a") as fh:
                fh.write("part 2024 output fixtures\n")
        return
    rc, out = run_checker(os.path.join(fx, "sacess12_v2023"), "--version", "v2023", "--method", "saCeSS",
                          "--nproc", "12", "--detail", "1", "--verbose", "1")
    ok(rc == 0, "the Jan-2024 saCeSS run (12 ranks) holds to the v2023 rules (%s)" % out.strip().splitlines()[-1:])
    rc, out = run_checker(os.path.join(fx, "shade_v2024"), "--version", "v2024", "--method", "shade",
                          "--nproc", "1", "--detail", "1", "--verbose", "1")
    ok(rc == 0, "the Jul-2024 shade run holds to the v2024 rules (%s)" % out.strip().splitlines()[-1:])
    rc, out = run_checker(os.path.join(fx, "sacess12_v2023"), "--version", "head", "--method", "saCeSS",
                          "--nproc", "12", "--detail", "1", "--verbose", "1")
    ok(rc == 1 and "unexpected hyper_gantt.m" in out and "missing convergence_id1.m" in out,
       "and the same run fails the head rules exactly where the deltas say it differs (D01, D05)")


def test_a_changed_head_format_needs_its_delta():
    """The claims on the b2>head transition name exact formats. v2023, v2024
    and b2 are frozen files, so only this transition can move: a head format
    that changes -- here, one character appended -- must stop being claimed
    and fail the completeness test, not be absorbed by a broad pattern."""
    sb, sh = load_set("b2"), load_set("head")
    absorbed = sorted((st, fmt) for st, fmt in sh - sb
                      if any(deltas.claims(d, "b2>head", st, fmt + "~") for d in deltas.DELTAS))
    ok(not absorbed, "no b2>head claim absorbs a changed head format (%d absorbed%s)"
       % (len(absorbed), (": %r" % (absorbed[0],)) if absorbed else ""))
    rec = [(st, fmt) for st, fmt in sh - sb if "COSHADE RECEPTION" in fmt]
    ok(len(rec) == 1, "the head inventory has the COSHADE RECEPTION format once (%d)" % len(rec))
    if rec:
        st, fmt = rec[0]
        mutated = fmt.replace("RECEPTION", "RECEPTlON")
        ok(not any(deltas.claims(d, "b2>head", st, mutated) for d in deltas.DELTAS),
           "a mutated COSHADE RECEPTION format is not absorbed by D14")


def test_h5_without_h5py_is_a_problem():
    """A results.h5 the checker cannot open must not pass as if checked."""
    saved = sys.modules.get("h5py", None)
    had = "h5py" in sys.modules
    sys.modules["h5py"] = None           # "import h5py" now raises ImportError
    try:
        probs = rules.h5_problems("/nonexistent/results.h5", "saCeSS", 3, 1)
    finally:
        if had:
            sys.modules["h5py"] = saved
        else:
            del sys.modules["h5py"]
    ok(bool(probs) and "h5py" in probs[0], "without h5py, an expected results.h5 is a problem (%r)" % probs[:1])


def test_unexpected_sibling_plot():
    """Only the master methods write <rundir>.m next to the run directory."""
    base = tempfile.mkdtemp()
    try:
        d = os.path.join(base, "out")
        synthetic_sacess(d)
        write(d + ".m", "x1_1 = [  0.1  ];\nend")
        rc, out = run_checker(d, "--version", "head", "--method", "saCeSS", "--nproc", "3", "--detail", "1",
                              "--hdf5", "0", "--json", "0", "--logfile", "1", "--verbose", "0")
        ok(rc == 1 and "unexpected out.m (next to the run directory)" in out,
           "a saCeSS run with a sibling out.m is reported")
    finally:
        shutil.rmtree(base)


def test_corpus_nproc_from_the_directory_name():
    """The 2024 saCeSS runs are named PL_<version>_sacess_<NP>_<run>: the
    rank count comes from the name, not from counting logfiles."""
    import check_2024_corpus as corpus
    ok(corpus.nproc_of("/x/old_results/PL_v3_0_0_sacess_12_02") == 12, "_sacess_12_ is 12 ranks")
    ok(corpus.nproc_of("PL_v3_2_0_sacess_48_05") == 48, "_sacess_48_ is 48 ranks")
    ok(corpus.nproc_of("PL_v3_0_0_shade_arch_cpbest1_1_02") is None, "a shade run has no rank count in its name")


if __name__ == "__main__":
    for name, fn in sorted(globals().items()):
        if name.startswith("test_") and callable(fn):
            fn()
    if FAILS:
        print("%d assertion(s) failed" % len(FAILS))
        sys.exit(1)
    print("all manifest tests pass")
