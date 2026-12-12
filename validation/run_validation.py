import argparse, os, sys
sys.path.insert(0, os.path.dirname(__file__))
from derivcheck.runner import run_provider, REGISTRY
from derivcheck.report import write_report

# FAMILIES ARE NOT REGISTRY ENTRIES. REGISTRY holds the synthetic providers, one
# name per problem, and they are cheap enough that the default is all of them.
# A family here is a whole benchmark suite reached through the CORE binary: the
# caller has to say WHICH problems of it (--ids), because building a provider
# means running the binary, and "all of them" is a different kind of request.
def _nist(ids, dump_dir):
    from derivcheck.providers.nist import make_providers
    return make_providers(ids, dump_dir=dump_dir)

FAMILIES = {"nist": _nist}


def _parse_ids(text, what):
    ids = []
    for part in text.split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part[1:]:
            a, b = part.split("-", 1)
            ids.extend(range(int(a), int(b) + 1))
        else:
            ids.append(int(part))
    if not ids:
        sys.exit("FATAL: --ids %r selects no problem of %s" % (text, what))
    return ids


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--providers", default=None,
                    help="synthetic providers by name (default: all of them)")
    ap.add_argument("--provider", default=None,
                    help="one benchmark FAMILY (%s), with --ids"
                         % ", ".join(sorted(FAMILIES)))
    ap.add_argument("--ids", default=None,
                    help="problem ids of --provider, e.g. 1,7,18,26 or 1-27")
    ap.add_argument("--dump-dir", default=None,
                    help="where the binary's dump files are written and deleted")
    ap.add_argument("--out", default="results/deriv")
    args = ap.parse_args()

    if args.provider is not None:
        if args.providers is not None:
            sys.exit("FATAL: --provider (a family) and --providers (synthetic "
                     "problems) are different requests; ask for one of them.")
        if args.provider not in FAMILIES:
            sys.exit("FATAL: no family %r (have: %s)"
                     % (args.provider, ", ".join(sorted(FAMILIES))))
        if args.ids is None:
            sys.exit("FATAL: --provider %s needs --ids" % args.provider)
        provs = FAMILIES[args.provider](_parse_ids(args.ids, args.provider),
                                        args.dump_dir)
    else:
        names = args.providers if args.providers is not None else ",".join(REGISTRY)
        provs = [REGISTRY[n]() for n in names.split(",") if n in REGISTRY]

    os.makedirs(args.out, exist_ok=True)
    results = [run_provider(p) for p in provs]

    # PER PROVIDER AND PER CHECK, on stdout. write_report puts the same numbers
    # in the markdown, but a gate whose verdict is a single PASS/FAIL line makes
    # the reader open a file to find out which problem and which check moved.
    for res in results:
        worst = max([r.get("max_rel", 0.0) for r in res["records"]] or [0.0])
        skipped = sum(1 for r in res["records"] if r.get("skipped"))
        print("%-22s %-4s  max_rel=%.3e  (%d checks%s)"
              % (res["provider"], "PASS" if res["all_passed"] else "FAIL",
                 worst, len(res["records"]),
                 ", %d skipped: no usable FD reference" % skipped if skipped else ""))
        for r in res["records"]:
            if r.get("skipped"):
                print("    SKIP %-13s point=%-9s the finite differences resolve "
                      "no entry here" % (r["kind"], r.get("point", "-")))
        for r in res["records"]:
            if not r["passed"]:
                print("    FAIL %-13s point=%-9s max_rel=%.3e"
                      % (r["kind"], r.get("point", "-"), r.get("max_rel", float("nan"))))

    ok = write_report(results, os.path.join(args.out, "VALIDATION_REPORT.md"),
                      os.path.join(args.out, "deriv_validation.h5"))
    print(f"gate: {'PASS' if ok else 'FAIL'}  ({len(results)} providers)")
    sys.exit(0 if ok else 1)

if __name__ == "__main__":
    main()
