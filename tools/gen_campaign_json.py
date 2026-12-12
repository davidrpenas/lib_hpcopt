#!/usr/bin/env python3
"""Build campaign JSON inputs for both methods (sacess, lshade=coshade) from the
base per-type JSON inputs, with a per-type time budget. Also ensures hdf5 output on.

Everything in inputs/campaign_json is written from here and nowhere else. The
ten files used to be hand-edited after generation -- the edit was the rename
below -- so the directory and the generator disagreed and there was no way to
tell an intended edit from a stale file. `--check` builds the ten files in
memory and compares them with the ones on disk, writing nothing; the login
suite runs it (block 1uc), as it runs tools/gen_nist_inputs.py --check."""
import json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import tree_components as TC  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
BASE = os.path.join(ROOT, "inputs", "json")
OUT = os.path.join(ROOT, "inputs", "campaign_json")

# per-type wall-clock budget (seconds) for the validation runs
MAXTIME = {
    "VEP": 600,
    "PLANG": 3600,
    "AMIGO": 3600,
    "BBOB": 600,
    "BBOBnoiseless": 600,
}


def detail_output(run):
    """<output> is the legacy spelling of <detail_output>: both reach
    test->detail_output, and --dump-config reports either as run.detail_output.
    The campaign inputs say the modern name, in the place the legacy one held,
    so that the two switches of the deliverable -- detail_output and
    hdf5_output -- are both visible in the file that turns them on."""
    return dict((("detail_output" if k == "output" else k), v)
                for k, v in run.items())


def artefacts():
    """[(file name, exact text)] for the ten campaign inputs."""
    out = []
    for name, mt in MAXTIME.items():
        if name == "PLANG" and not TC.plang_present(ROOT):
            continue        # main() says so: the PLANG problems are not in this tree
        d = json.load(open(os.path.join(BASE, name + ".json")))
        d["run"] = detail_output(d.setdefault("run", {}))
        d["run"]["hdf5_output"] = 1
        d["run"].setdefault("stopping_criteria", {})["maxtime"] = mt
        # One repetition per job: scripts/campaign_json_array.sh loops over the
        # runs itself. The BBOB bases are exact twins of their XML now (n_run 10
        # for the noisy one, nothing for the noiseless one), and this is where
        # the campaign's setting is applied -- in place for BBOB, appended for
        # BBOBnoiseless, which is exactly where the old bases carried it, so the
        # ten files keep their bytes.
        if name in ("BBOB", "BBOBnoiseless"):
            d["run"]["stopping_criteria"]["n_run"] = 1
        for tag, method in (("sacess", "saCeSS"), ("lshade", "coshade")):
            v = json.loads(json.dumps(d))
            v["method"]["@name"] = method
            out.append(("%s_%s.json" % (name, tag), json.dumps(v, indent=2), d["run"]["typebench"], mt))
    return out


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    check = "--check" in argv
    unknown = [a for a in argv if a != "--check"]
    if unknown:
        raise SystemExit("gen_campaign_json: unknown argument %r (only --check)" % unknown[0])
    files = artefacts()
    bad = 0
    if not TC.plang_present(ROOT):
        if not TC.skip(TC.PLANG, "inputs/campaign_json/PLANG_*.json not %s"
                       % ("checked" if check else "written")):
            bad += 1
    if check:
        for name, text, _, _ in files:
            path = os.path.join(OUT, name)
            try:
                on_disk = open(path, encoding="utf-8").read()
            except IOError:
                print("MISSING:", name); bad += 1; continue
            if on_disk != text:
                print("DIFFERS:", name); bad += 1
        print("gen_campaign_json --check: %d file(s) checked, %d differ" % (len(files), bad))
        return 1 if bad else 0
    os.makedirs(OUT, exist_ok=True)
    for name, text, typebench, mt in files:
        open(os.path.join(OUT, name), "w").write(text)
        print("%s  maxtime=%s  typebench=%s" % (name, mt, typebench))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
