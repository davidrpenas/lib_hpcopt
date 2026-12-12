#!/usr/bin/env python3
"""Every shipped XML input round-trips through JSON to the SAME configuration.

Block 1r proves the claim on hand-written twins: a handful of inputs, each
written twice, each aimed at one element. This block proves it on the inputs the
library actually ships. Every inputs/**/*.xml has its JSON twin next to it, same
basename (written by tools/gen_json_inputs.py, the NIST ones by
tools/gen_nist_inputs.py through the same converter); this dumps BOTH with
--dump-config and requires the two dumps -- and what the two routes print on
stderr -- to be identical. The five named examples in inputs/json are compared
with their sources the same way. A field the generator drops, a lexeme it turns
into a different number, an element it cannot express -- each of them shows up
here as a named line in a named input instead of as a different best value three
hours into a run. Block 1uc is the other half: every twin is what its generator
writes, so a twin edited by hand cannot pass here for a generated one.

The test is therefore about TWO things at once, and says which one failed:

  * the generator, which has to be able to express every shape the shipped
    inputs use -- the repeated <point>, the fx attribute, the comma vectors,
    the Fortran "-5d0" of <lb> and the "-inf" of <cl>;
  * the JSON front end, which has to turn that back into the same document.

WHAT IS SKIPPED AND WHY, BY BUILD. A binary built with MPI2 exits 31 ("Not run
sequential eSS with MPI!") for the two sequential methods, <method
name="ScatterSearch"> and <method name="shade">, before any configuration is
dumped; a binary built without MPI exits 32 for the other seven. The script ASKS
the binary which it is (input_harness.detect_build) and expects each input to be
refused exactly when its method is one this build refuses -- with that code, on
both routes, printing the same stderr -- and to dump with rc 0 otherwise. So an
MPI binary dumps 96 shipped inputs and refuses 28, a sequential one (block 1us)
dumps those 28 and refuses the rest. The 28 are also listed by name below
(SEQUENTIAL_ONLY), and the list is not allowed to rot: it must be exactly the set
of shipped inputs whose method is ScatterSearch or shade.
$HPCOPT_EXPECT_BUILD=mpi|seq makes a binary of the other kind a failure.

THE LAST CASE IS SYNTHETIC, ON PURPOSE. No shipped input carries <seed>,
<delete>, <finish>, <initiate>, <intens>, <regenerate>, the merit/distance
filter block, or a <point> with an fx attribute, so a sweep over the shipped
inputs alone would leave the generator's cover of those fields unmeasured and
call it green. all_fields.xml below writes every element the parser reads that
the shipped inputs do not, and goes through exactly the same comparison.

Usage: python3 validation/test_input_parity.py   (needs the CORE binary and its
                                                  runtime environment; runs from
                                                  the repo root, which is where
                                                  lib/misqp/gnu/libmisqp.so is
                                                  resolved from)
Exit 0 iff every non-skipped input round-trips, 0 with SKIP if the binary is not
built or cannot be loaded.
"""
import os
import sys
import tempfile

# the shared helpers live next to this file (dump as bytes, the stderr signature)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import input_harness as H  # noqa: E402

# $HPCOPT_BIN overrides which binary is measured -- the CMake build's
# bin/paralleltestbed_CORE_cmake, a pinned bin/CORE_*. Default unchanged.
BIN = os.environ.get("HPCOPT_BIN", "./bin/paralleltestbed_CORE")

# The shipped inputs whose method only a sequential build runs. See the header.
SEQUENTIAL_ONLY = frozenset((
    "inputs/AMIGO/TEMPLATE_B2_SHADE.xml",
    "inputs/AMIGO/TEMPLATE_B4_SHADE.xml",
    "inputs/AMIGO/TEMPLATE_B5_SHADE.xml",
    "inputs/AMIGO/TEMPLATE_B6_SHADE.xml",
    "inputs/AMIGO/TEMPLATE_CUSTOM_SEC.xml",
    "inputs/AMIGO/TEMPLATE_Nfkb_SEC.xml",
    "inputs/AMIGO/template_b2_sacess_2.xml",
    "inputs/PEtab_PL_v3_0_0_SACESS_LS_SEC.xml",
    "inputs/PEtab_PL_v3_0_0_SACESS_SEC.xml",
    "inputs/PEtab_PL_v3_0_0_SACESS_SEC_LS_shade.xml",
    "inputs/PEtab_PL_v3_0_0_SACESS_SEC_shade.xml",
    "inputs/PEtab_PL_v3_0_1_SACESS_LS_SEC.xml",
    "inputs/PEtab_PL_v3_0_1_SACESS_SEC.xml",
    "inputs/PEtab_PL_v3_0_1_SACESS_SEC_LS_shade.xml",
    "inputs/PEtab_PL_v3_0_1_SACESS_SEC_shade.xml",
    "inputs/PEtab_PL_v3_1_0_SACESS_LS_SEC.xml",
    "inputs/PEtab_PL_v3_1_0_SACESS_SEC.xml",
    "inputs/PEtab_PL_v3_1_0_SACESS_SEC_LS_shade.xml",
    "inputs/PEtab_PL_v3_1_0_SACESS_SEC_shade.xml",
    "inputs/PEtab_PL_v3_2_0_SACESS_LS_SEC.xml",
    "inputs/PEtab_PL_v3_2_0_SACESS_SEC.xml",
    "inputs/PEtab_PL_v3_2_0_SACESS_SEC_LS_shade.xml",
    "inputs/PEtab_PL_v3_2_0_SACESS_SEC_shade.xml",
    "inputs/PEtab_PL_v4_0_0_SACESS_LS_SEC.xml",
    "inputs/PEtab_PL_v4_0_0_SACESS_SEC.xml",
    "inputs/PEtab_PL_v4_0_0_SACESS_SEC_LS_shade.xml",
    "inputs/PEtab_PL_v4_0_0_SACESS_SEC_shade.xml",
    "inputs/template_circadian_sacess2.xml",
))

# A synthetic case in the method a sequential build runs. That build does not
# parse <parallelization> at all (input_module.c, #if OPENMP || MPI2), so the
# block may stay: it is in the grammar and simply not read.
SEQUENTIAL_TWIN = (('<method name="saCeSS">', '<method name="ScatterSearch">'),
                   ('<method name="coshade">', '<method name="shade">'))


def for_build(xml_text, build):
    if build == "seq":
        for a, b in SEQUENTIAL_TWIN:
            xml_text = xml_text.replace(a, b)
    return xml_text

# Every element the parser reads that no shipped input writes. <cl>/<cu> need an
# <ineq>, the fx attribute needs a <point>, and there are two <point>s because
# one point and several are different code on both routes.
#
# <delete> IS BACK IN THIS TEMPLATE. It was left out while global_options.delete1
# was kept as removeSpace(extract_element_uniq(...)) with no strdup, unlike its
# neighbours loptions->solver and loptions->finish: the field pointed into a
# buffer input_release_scratch() frees, so the dump printed a different string on
# two runs of the SAME route -- the "the dump is a function of its input" property
# of block 1p failing in the parser, in both formats equally, and not something
# this test could have expressed as a difference between the routes. The field has
# its own copy now (input_module.c), so the element belongs here like every other
# one no shipped input writes.
ALL_FIELDS_XML = """<xml>
    <run>
        <typebench> customized </typebench>
        <id> 0 </id>
        <log_scale> 0 </log_scale>
        <detail_output> 1 </detail_output>
        <hdf5_output> 1 </hdf5_output>
        <json_output> 1 </json_output>
        <logfile> 0 </logfile>
        <verbose> 1 </verbose>
        <seed> 20260914 </seed>
        <local_search> 1 </local_search>
        <stopping_criteria>
            <maxevaluation> 1000 </maxevaluation>
            <maxtime> 2 </maxtime>
            <vtr> -40.9575 </vtr>
            <n_run> 3 </n_run>
        </stopping_criteria>
    </run>
    <method name="saCeSS">
        <user_options>
            <weight> 1 </weight>
            <tolc> 1e-5 </tolc>
            <prob_bound> 0.5 </prob_bound>
            <nstuck_solution> 20 </nstuck_solution>
            <strategy> 2 </strategy>
            <inter_save> 0 </inter_save>
        </user_options>
        <global_options>
            <dim_ref> 8 </dim_ref>
            <ndiverse> 40 </ndiverse>
            <initiate> 1 </initiate>
            <combination> 2 </combination>
            <regenerate> 3 </regenerate>
            <delete> never </delete>
            <intens> 10 </intens>
            <tolf> 1e-4 </tolf>
            <diverse_criteria> 1 </diverse_criteria>
            <tolx> 1e-3 </tolx>
            <n_stuck> 5 </n_stuck>
        </global_options>
        <local_options>
            <solver> dhc </solver>
            <finish> dhc </finish>
            <tol> 2 </tol>
            <evalmax> 5000 </evalmax>
            <iterprint> 1 </iterprint>
            <n1> 1 </n1>
            <n2> 10 </n2>
            <balance> 0.25 </balance>
            <bestx> 0 </bestx>
            <merit_filter> 1 </merit_filter>
            <distance_filter> 1 </distance_filter>
            <thfactor> 0.2 </thfactor>
            <maxdistfactor> 0.1 </maxdistfactor>
            <wait_maxdist_limit> 20 </wait_maxdist_limit>
            <wait_th_limit> 20 </wait_th_limit>
        </local_options>
    </method>
    <parallelization name="cooperative">
        <reception_threshold> 1 </reception_threshold>
        <evals_threshold> 500 </evals_threshold>
        <mult_num_sendSol> 10 </mult_num_sendSol>
        <minimum_num_sendSol> 20 </minimum_num_sendSol>
        <migration_max_time> 10 </migration_max_time>
    </parallelization>
    <problem>
        <dim> 4 </dim>
        <ineq> 3 </ineq>
        <neq> 0 </neq>
        <int_var> 3 </int_var>
        <bin_var> 0 </bin_var>
        <lb> 0d0,0,0,0 </lb>
        <ub> 10d0,10,10,10 </ub>
        <cl> -inf,-inf,-inf </cl>
        <cu> 8,10,5 </cu>
        <point fx="-40.9575"> 3,4,5,1 </point>
        <point fx="1.2345678901234567"> 1,2,3,4 </point>
    </problem>
</xml>
"""

# The lines all_fields.xml exists to put in the dump. Identity is not enough:
# two dumps agree trivially when both loaders ignored the element under test.
ALL_FIELDS_EXPECT = [
    "run.seed=20260914",
    "run.detail_output=1",
    "run.hdf5_output=1",
    "run.json_output=1",
    "run.logfile=0",
    "stopping_criteria.n_run=3",
    "global_options.regenerate=3",
    "global_options.delete=never",
    "global_options.initiate=1",
    "global_options.intens=10",
    "local_options.finish=dhc",
    "local_options.merit_filter=1",
    "local_options.wait_th_limit=20",
    "problem.cl=-inf,-inf,-inf",
    "problem.cu=8,10,5",
    "problem.number_init_sol=2",
    "problem.point[000]=3,4,5,1",
    "problem.point[000].fx=-40.957500000000003",
    "problem.point[001]=1,2,3,4",
    "problem.point[001].fx=1.2345678901234567",
]

# <local_solvers>, which only the shade/coshade templates write and always as a
# string: the roulette pair, with the <solver> it excludes left empty.
LOCAL_SOLVERS_XML = (ALL_FIELDS_XML
                     .replace('<method name="saCeSS">', '<method name="coshade">')
                     .replace("<solver> dhc </solver>",
                              "<solver></solver>\n"
                              "            <local_solvers> dhc, nlopt.SBPLX </local_solvers>"))
LOCAL_SOLVERS_EXPECT = [
    "local_options.local_solvers=dhc,nlopt.SBPLX",
    "local_options.solver=",
]


def local_solvers_as_array(doc):
    """The JSON-only spelling of the pair: an array of the two names, which
    json_input.c comma-joins, so the parser must read the very text the
    string spelling gives it."""
    doc["method"]["local_options"]["local_solvers"] = ["dhc", "nlopt.SBPLX"]
    return doc


# (file name, XML text, lines the dump must contain, edit of the generated
# JSON or None). Converted on the spot: they are not shipped, and each writes
# what no shipped input does.
SYNTHETIC = [
    ("all_fields.xml", ALL_FIELDS_XML, ALL_FIELDS_EXPECT, None),
    ("local_solvers.xml", LOCAL_SOLVERS_XML, LOCAL_SOLVERS_EXPECT, None),
    ("local_solvers_array.xml", LOCAL_SOLVERS_XML, LOCAL_SOLVERS_EXPECT, local_solvers_as_array),
]

FAIL = 0


def say_fail(what, detail=""):
    global FAIL
    print("FAIL: %s" % what)
    for line in detail.splitlines()[:14]:
        print("      %s" % line)
    FAIL = 1


# Bytes for the report only: the dump is compared as BYTES (input_harness.py).
text = H.text


def dump(path):
    """--dump-config <path> -> (rc, stdout bytes, stderr bytes, both as text)"""
    rc, out, err = H.dump(BIN, path)
    return rc, out, err, text(out + err)


# The five named examples in inputs/json/: each must say what its source says.
NAMED = [
    ("inputs/Python_P1.xml",              "inputs/json/VEP.json"),
    ("inputs/PEtab_PL_v3_0_0_SACESS.xml", "inputs/json/PLANG.json"),
    ("inputs/campaign/B6_sacess.xml",     "inputs/json/AMIGO.json"),
    ("inputs/bbob_noise_sacess.xml",      "inputs/json/BBOB.json"),
    ("inputs/bbob_noiseless_sacess.xml",  "inputs/json/BBOBnoiseless.json"),
]


def twin_of(src):
    """The shipped JSON twin of a shipped XML: the file next to it, same
    basename (tools/gen_json_inputs.py writes them, tools/gen_nist_inputs.py the
    NIST ones)."""
    return os.path.splitext(src)[0] + ".json"


def shipped_inputs(root):
    """Every shipped XML input. Hidden directories are working copies
    (inputs/.bak_*) rather than shipped inputs, and are left out."""
    found = []
    for dirpath, dirnames, filenames in os.walk(os.path.join(root, "inputs")):
        dirnames[:] = sorted(d for d in dirnames if not d.startswith("."))
        for fn in sorted(filenames):
            if fn.endswith(".xml"):
                found.append(os.path.relpath(os.path.join(dirpath, fn), root))
    return sorted(found)


def main():
    global FAIL
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    os.chdir(root)
    sys.path.insert(0, root)
    sys.path.insert(0, os.path.join(root, "tools"))   # gen_json_inputs.py lives there
    import tree_components as TC

    if not os.access(BIN, os.X_OK):
        print("SKIP: %s not built" % BIN)
        return 0
    rc, _, _, _ = dump(H.PROBE_INPUT)
    if rc == 127:
        print("SKIP: rc=127, the binary could not be loaded (missing library)")
        return 0
    try:
        build = H.detect_build(BIN)
    except RuntimeError as exc:
        say_fail(str(exc))
        return 1
    want = os.environ.get("HPCOPT_EXPECT_BUILD")
    if want and want != build:
        say_fail("HPCOPT_EXPECT_BUILD=%s but %s is a %s build" % (want, BIN, build))
        return 1
    print("binary: %s (%s build)" % (BIN, build))

    try:
        import gen_json_inputs as gen
    except ImportError as exc:
        say_fail("tools/gen_json_inputs.py is not importable", str(exc))
        return 1

    # THE 28 CANNOT ROT: the inputs that name a sequential method are computed
    # from the files and must be exactly the list at the top.
    seq_inputs = set(s for s in shipped_inputs(root)
                     if H.method_of(s) in H.SEQUENTIAL_METHODS)
    expect_seq = SEQUENTIAL_ONLY
    named = NAMED
    if not TC.plang_present(root):
        # The public snapshot has no PLANG run configurations: their entries of
        # the list, and the named example inputs/json/PLANG.json, are not here.
        if not TC.skip(TC.PLANG, "%d sequential-only inputs and the named example inputs/json/PLANG.json"
                       % sum(1 for s in SEQUENTIAL_ONLY if TC.is_plang(s))):
            FAIL = 1
        expect_seq = frozenset(s for s in SEQUENTIAL_ONLY if not TC.is_plang(s))
        named = [(s, d) for s, d in NAMED if not TC.is_plang(s)]
    if seq_inputs != expect_seq:
        say_fail("SEQUENTIAL_ONLY is stale",
                 "only in the list: %s\nonly in inputs/: %s"
                 % (sorted(expect_seq - seq_inputs),
                    sorted(seq_inputs - expect_seq)))

    workdir = tempfile.mkdtemp(prefix="input_parity_")

    # (label, XML, its JSON twin, lines the dump must contain). The shipped XML
    # are compared with the SHIPPED twin next to them -- the file a user runs,
    # which block 1uc checks is what the generator writes -- and so are the
    # five named examples; only the synthetic cases are converted here.
    cases = []
    no_twin = 0
    for src in shipped_inputs(root):
        jpath = twin_of(src)
        if not os.path.isfile(jpath):
            say_fail("%s: no shipped JSON twin %s -- run tools/gen_json_inputs.py"
                     % (src, jpath))
            no_twin += 1
            continue
        cases.append((src, src, jpath, []))
    for src, dst in named:
        cases.append(("%s / %s" % (src, dst), src, dst, []))
    for n, (name, xml_text, expect_lines, json_edit) in enumerate(SYNTHETIC):
        src = os.path.join(workdir, name)
        with open(src, "w") as f:
            f.write(for_build(xml_text, build))
        try:
            doc = gen.build(src)
            if json_edit is not None:
                doc = json_edit(doc)
        except Exception as exc:
            say_fail("%s (synthetic): the generator could not convert it" % name,
                     "%s: %s" % (type(exc).__name__, exc))
            continue
        jpath = os.path.join(workdir, "%03d.json" % n)
        with open(jpath, "w") as f:
            f.write(gen.dumps(doc))
        cases.append(("%s (synthetic)" % name, src, jpath, expect_lines))

    equal = skipped = 0
    different = no_twin
    for label, src, jpath, expect in cases:
        rcx, outx, errx, allx = dump(src)
        rcj, outj, errj, allj = dump(jpath)

        refused = H.refused_by(build, H.method_of(src))
        if refused is not None:
            skipped += 1
            if rcx != refused or rcj != refused:
                say_fail("%s: a %s build refuses its method with rc=%d, but the XML "
                         "exited %d and the JSON twin %d" % (label, build, refused, rcx, rcj),
                         allx + allj)
            elif H.stderr_signature(errx) != H.stderr_signature(errj):
                say_fail("%s: refused on both routes, with different stderr" % label,
                         allx + allj)
            else:
                print("skip: %s (rc=%d on both routes: a %s build refuses %s)"
                      % (label, refused, build, H.method_of(src)))
            continue

        if rcx != 0:
            say_fail("%s: the XML did not dump (rc=%d): the input is broken, or "
                     "its method is not what this test thinks" % (label, rcx), allx)
            different += 1
            continue
        if rcj != 0:
            say_fail("%s: the JSON twin did not dump (rc=%d)" % (label, rcj),
                     allj)
            different += 1
            continue
        if outx != outj:
            say_fail("%s: the two dumps differ" % label,
                     H.first_differences(outx, outj))
            different += 1
            continue
        sx, sj = H.stderr_signature(errx), H.stderr_signature(errj)
        if sx != sj:
            # stdout is the configuration, stderr is what the run tells its
            # author about it. The circadian twins agreed on the first and not on
            # the second for years: only the JSON route warned, about a key "x"
            # the generator had made out of a stray ">" in the XML.
            say_fail("%s: the two routes print different stderr" % label,
                     "\n".join(["xml : %s" % l for l in sx] + ["json: %s" % l for l in sj]))
            different += 1
            continue
        missing = [l for l in expect if l not in text(outx).splitlines()]
        if missing:
            say_fail("%s: the dumps agree but do not contain what the case is "
                     "about" % label, "\n".join("missing: " + m for m in missing))
            different += 1
            continue
        equal += 1

    print("")
    print("RESULT (%s build): %d equal / %d different / %d skipped"
          % (build, equal, different, skipped))
    if different == 0 and FAIL == 0:
        print("PASS: every shipped XML round-trips through JSON to the same "
              "configuration")
    else:
        print("FAIL: XML/JSON round-trip parity")
        FAIL = 1
    return FAIL


if __name__ == "__main__":
    sys.exit(main())
