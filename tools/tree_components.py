"""tree_components.py: the components a tree of this repository may lack, for
the Python generators and tests -- the rule of validation/run_all_tests.sh's
have_component / skip_component.

The public snapshot of this repository leaves out the PLANG PEtab problems:
their model projects AND their run configurations (inputs/PEtab_PL_*,
inputs/json/PLANG.json, inputs/campaign_json/PLANG_*.json), which carry the
problems' boxes. A generator or a test that reads one of those files asks
plang_present() first. When the files are absent, skip() prints
"SKIP: PLANG problems not in this tree (...)", logs one "part" entry in
$HPCOPT_SUITE_SKIPS (the suite's summary counts it) and returns True; under
HPCOPT_SUITE_REQUIRE_ALL=1 it prints a FAIL line instead and returns False, so
that a full tree cannot lose them unnoticed. In a full tree nothing changes:
plang_present() is True and no case is skipped.
"""
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

PLANG = "PLANG problems"
# Presence is decided by the run configuration every PLANG case starts from.
PLANG_PROBE = "inputs/PEtab_PL_v3_0_0_SACESS.xml"

_logged = set()


def plang_present(root=ROOT):
    """True when the PLANG run configurations are in the tree."""
    return os.path.isfile(os.path.join(root, PLANG_PROBE))


def is_plang(path):
    """True for a path of a PLANG run configuration (XML, JSON twin, the named
    example inputs/json/PLANG.json or a campaign input PLANG_*.json)."""
    base = os.path.basename(path)
    return base.startswith("PEtab_PL_") or base.startswith("PLANG")


def skip(component, what):
    """Say that the cases of `component` named by `what` are not run. True:
    skipped and logged; False: HPCOPT_SUITE_REQUIRE_ALL=1, a FAIL line was
    printed and the caller must count a failure."""
    if os.environ.get("HPCOPT_SUITE_REQUIRE_ALL") == "1":
        print("FAIL: %s not in this tree (%s), and HPCOPT_SUITE_REQUIRE_ALL=1" % (component, what))
        return False
    print("SKIP: %s not in this tree (%s)" % (component, what))
    log = os.environ.get("HPCOPT_SUITE_SKIPS")
    if log and component not in _logged:
        _logged.add(component)
        with open(log, "a") as fh:
            fh.write("part %s\n" % component)
    return True
