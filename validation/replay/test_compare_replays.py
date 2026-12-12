#!/usr/bin/env python3
"""compare_replays.py must explain an allowlisted difference and refuse any other."""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FAILS = []


def ok(cond, what):
    print(("ok  : " if cond else "FAIL: ") + what)
    if not cond:
        FAILS.append(what)


def tree(base, side, stdout, log, notes="", fx="fx", files=None, rc=None):
    root = os.path.join(base, side, fx, "out")
    os.makedirs(root)
    open(os.path.join(root, "logfile_id1"), "w").write(log)
    for name, text in (files or {}).items():
        # "<ROOT>.m" is the plot written NEXT to the replay root
        path = root + name[len("<ROOT>"):] if name.startswith("<ROOT>") else os.path.join(root, name)
        open(path, "w").write(text)
    open(root + ".stdout.rank0", "w").write(stdout.replace("<ROOT>", root))
    open(root + ".notes.rank0", "w").write(notes)
    if rc is not None:
        open(os.path.join(base, side, fx, "rc"), "w").write("%d\n" % rc)


def run(base):
    p = subprocess.run([sys.executable, os.path.join(HERE, "compare_replays.py"),
                        os.path.join(base, "b2"), os.path.join(base, "head")],
                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True)
    return p.returncode, p.stdout


def case(b2_out, head_out, b2_log, head_log, b2_notes="", fx="fx", b2_files=None, head_files=None,
         b2_rc=None, head_rc=None):
    base = tempfile.mkdtemp()
    try:
        tree(base, "b2", b2_out, b2_log, b2_notes, fx, b2_files, b2_rc)
        tree(base, "head", head_out, head_log, "", fx, head_files, head_rc)
        return run(base)
    finally:
        shutil.rmtree(base)


SAME = "* SOLVER :: ScatterSearch\n GRAPH PATH               : <ROOT>\n"
rc, out = case(SAME, SAME, "x\n", "x\n")
ok(rc == 0, "two identical replays pass")
rc, out = case("    Version solver : saCeSS\n", "    Solver version : saCeSS\n", "x\n", "x\n")
ok(rc == 0 and "SOLVER-VERSION" in out, "the 2aef686 label change is explained by its rule")
rc, out = case(SAME, SAME, "\tID[1] - ADAPTING THREAD -- new balance 0.250000, new size of refset 5, new ncounter 4 - TIME[1.000000]\n",
               "\tID[1] - ADAPTING THREAD -- new balance 0.250000, new size of refset 5, new ncounter 4 - TIME[1.000000] gsolver=1 size_dim_de=5 de_f=0.5 de_cr=0.90000000000000002 mt_str=1\n")
ok(rc == 0 and "ADAPT-DE-FIELDS" in out, "the 11d7242 DE fields are explained by their rule")
rc, out = case(SAME, SAME, "x\n", "y\n")
ok(rc == 1, "an unexplained logfile difference fails")
rc, out = case(SAME, SAME, "x\n", "x\n", "ABSENT printcoshadeadapt_\n")
ok(rc == 0, "a HEAD-only entry point absent in b2 is allowed")
rc, out = case(SAME, SAME, "x\n", "x\n", "ABSENT printsomethingelse_\n")
ok(rc == 1, "any other absent entry point fails")

# a sequential run that never reaches its VTR: b2 cast the time to int
NOT_B2 = "TOTAL TIME TO REACH VTR : -2147483648.000000\n"
NOT_HEAD = "TOTAL TIME TO REACH VTR : not reach\n"
rc, out = case(NOT_B2, NOT_HEAD, "x\n", "x\n", fx="shade_seq")
ok(rc == 0 and "SEQ-VTR-NOT-REACHED" in out, "the int cast of a never-reached time (6808907) is explained on shade_seq")
rc, out = case(NOT_B2, NOT_HEAD, "x\n", "x\n", fx="fx")
ok(rc == 1, "and not on a fixture the rule does not name")

# a master method: b2's plot() ends the run on the run directory (286ba05)
GRAPHS = "* SOLVER :: hyper\n************ GRAPHS GENERATED ***********************\n GRAPH PATH : <ROOT>\n"
rc, out = case("* SOLVER :: hyper\n", GRAPHS, "x\n", "x\n", fx="hyper3",
               b2_files={"<ROOT>.m": "function [ timeline linebest ] = convergence()\n"},
               head_files={"<ROOT>.m": "x1_1 = [  0.1  ];\nend", "gantt.m": "clear all;\n"}, b2_rc=1, head_rc=0)
ok(rc == 0 and "PLOT-EISDIR-EXIT" in out, "b2's exit in plot() on hyper3: its plot files and graph lines are out of scope")
rc, out = case("* SOLVER :: hyper\n", GRAPHS, "x\n", "x\n", fx="fx",
               b2_files={"<ROOT>.m": "function [ timeline linebest ] = convergence()\n"},
               head_files={"<ROOT>.m": "x1_1 = [  0.1  ];\nend", "gantt.m": "clear all;\n"}, b2_rc=1, head_rc=0)
ok(rc == 1, "the same differences on a fixture the rules do not name fail")
# the real shape: graphs_message's banner opens with an empty line of its own
END_B2 = "* SOLVER :: hyper\nf-1 DIM 10 fbest: 79.48\n"
END_HEAD = END_B2 + "\n************ GRAPHS GENERATED ***********************\n\n GRAPH PATH : <ROOT>\n"
rc, out = case(END_B2, END_HEAD, "x\n", "x\n", fx="coshade3", b2_rc=1, head_rc=0)
ok(rc == 0, "the empty line graphs_message opens with goes with it (%s)" % out.strip().splitlines()[:1])
rc, out = case(END_B2, END_B2 + "\n", "x\n", "x\n", fx="coshade3", b2_rc=1, head_rc=0)
ok(rc == 1, "but an empty line with no banner after it is still a difference")
rc, out = case(SAME, SAME, "x\n", "x\n", fx="sacess3", b2_rc=1, head_rc=0)
ok(rc == 1, "a b2 replay that exits nonzero where no rule expects it fails")
rc, out = case(SAME, SAME, "x\n", "x\n", fx="hyper3", b2_rc=0, head_rc=1)
ok(rc == 1, "a head replay that exits nonzero always fails")


def fired(out, rule):
    """How often the report says a rule fired."""
    m = re.search(r"rule %s\s+\S+\s+fired\s+(\d+) time" % re.escape(rule), out)
    return int(m.group(1)) if m else -1


# 2026-10-23 (fix/negative-cost-sequential): the targets with %.17g, D37 -- b2's %.10lf read back
rc, out = case("    Value To Reach           : 80.4800000000\n    [DEFAULT] Value To Reach : "
               "-1000000000000000019884624838656.0000000000\n",
               "    Value To Reach           : 80.480000000000004\n    [DEFAULT] Value To Reach : -1e+30\n",
               "x\n", "x\n")
ok(rc == 0 and fired(out, "VTR-BANNER-G") == 2, "the %.17g targets (74dcf04) are explained by their rule")
rc, out = case("    Value To Reach           : 80.4900000000\n", "    Value To Reach           : 80.480000000000004\n",
               "x\n", "x\n")
ok(rc == 1, "and a different target is still a difference")
# the plot's axes decided by the data, D36: b2's one line against head's block
B2_PLOT = ("stairs(timeline,linebest,'-r');\nset(gca, 'YScale', 'log','XScale', 'log','FontSize',12,'TickDir','out',"
           "'Box','On','LineWidth',2.0);\ntitle('Convergence curves');\nend")
HEAD_PLOT = ("stairs(timeline,linebest,'-r');\nplotted_fx = [ linebest(:); p1_1(:) ];\n"
             "plotted_t = [ timeline(:); x1_1(:) ];\nset(gca,'FontSize',12,'TickDir','out','Box','On','LineWidth',2.0);\n"
             "if (all(plotted_fx > 0))\nset(gca, 'YScale', 'log');\nend\nif (all(plotted_t > 0))\n"
             "set(gca, 'XScale', 'log');\nend\ntitle('Convergence curves');\nend")
rc, out = case(SAME, SAME, "x\n", "x\n", b2_files={"convergence_id1.m": B2_PLOT},
               head_files={"convergence_id1.m": HEAD_PLOT})
ok(rc == 0 and fired(out, "PLOT-SCALE-AXIS") == 2 and fired(out, "PLOT-SCALE-DATA") == 4,
   "the plot's axes decided by the data (c8073b3, d960f7f) are explained by their rules")
rc, out = case(SAME, SAME, "x\n", "x\n", b2_files={"convergence_id1.m": B2_PLOT},
               head_files={"convergence_id1.m": HEAD_PLOT[:-len("\nend")]})
ok(rc == 1, "and the plot's own closing end is still compared (drop_next takes one end per axis)")
rc, out = case(SAME, SAME, "x\n", "x\n", b2_files={"convergence_id1.m": B2_PLOT},
               head_files={"convergence_id1.m": HEAD_PLOT.replace("title(", "xlabel(")})
ok(rc == 1, "and so is every other line of the plot")
sys.exit(1 if FAILS else 0)
