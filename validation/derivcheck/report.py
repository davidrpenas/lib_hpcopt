import h5py, numpy as np

def _verdict(p): return "PASS" if p else "FAIL"

def write_report(results, md_path, h5_path):
    all_ok = True
    lines = ["# Derivative Validation Report", ""]
    for res in results:
        all_ok = all_ok and res["all_passed"]
        lines += [f"## {res['provider']}  (git {res['git_sha']}, job {res['slurm_job_id']})",
                  f"**Overall: {_verdict(res['all_passed'])}**", "",
                  "| point | check | max_rel | best_h | verdict |",
                  "|---|---|---|---|---|"]
        for r in res["records"]:
            lines.append(f"| {r['point']} | {r['kind']} | {r.get('max_rel', float('nan')):.3e} "
                         f"| {r.get('best_h', 0.0):.1e} | {_verdict(r['passed'])} |")
        lines.append("")
    with open(md_path, "w") as f:
        f.write("\n".join(lines))
    with h5py.File(h5_path, "w") as h:
        for res in results:
            g = h.create_group(res["provider"])
            g.attrs["git_sha"] = res["git_sha"]
            g.attrs["all_passed"] = res["all_passed"]
            for i, r in enumerate(res["records"]):
                d = g.create_group(f"rec{i}")
                d.attrs["point"] = r["point"]; d.attrs["kind"] = r["kind"]
                d.attrs["passed"] = r["passed"]
                if "per_comp" in r:
                    d.create_dataset("per_comp", data=np.asarray(r["per_comp"]))
    return bool(all_ok)
