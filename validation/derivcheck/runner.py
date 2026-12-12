import os, subprocess
import numpy as np
from .references import Rosenbrock, Sphere, LinearLSQ
from .points import point_battery
from .verify import (verify_gradient, verify_jacobian, verify_hessian,
                     verify_lsq_identities)

REGISTRY = {
    "rosenbrock2": lambda: Rosenbrock(2),
    "sphere5":     lambda: Sphere(5),
    "linlsq_8x4":  lambda: LinearLSQ(8, 4, seed=0),
}

def git_sha():
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"],
                                       stderr=subprocess.DEVNULL).decode().strip()
    except Exception:
        return "unknown"

def battery_of(prov, n_random=8, seed=0):
    """The generic battery, unless the provider owns one.

    A provider backed by a real model cannot always be evaluated everywhere in
    its box -- several NIST models overflow in part of theirs -- and it is the
    provider, not this loop, that knows where. `own_battery` is the hook; a
    provider without it gets the Latin-hypercube battery exactly as before."""
    own = getattr(prov, "own_battery", None)
    if own is not None:
        return own(n_random=n_random, seed=seed)
    return point_battery(prov, n_random=n_random, seed=seed)


# A check whose finite-difference reference resolved nothing is recorded as a
# skip (verify.py), because a reference that carries no information is not
# evidence either way. This is what stops a provider from passing by skipping:
# every kind of check that ran at all has to have produced a real verdict at
# this many points.
MIN_EVIDENCE = 3

def _evidence(prov, records):
    out = []
    kinds = {}
    for r in records:
        if r["kind"] in ("gradient", "jacobian"):
            k = kinds.setdefault(r["kind"], [0, 0])
            k[1] += 1
            if not r.get("skipped"):
                k[0] += 1
    for kind, (real, total) in sorted(kinds.items()):
        out.append({"kind": "evidence", "name": prov.name,
                    "point": kind, "max_rel": 0.0,
                    "verdicts": real, "checks": total,
                    "passed": bool(real >= min(MIN_EVIDENCE, total))})
    return out


def run_provider(prov, n_random=8, seed=0):
    records = []
    for label, x in battery_of(prov, n_random=n_random, seed=seed):
        checks = []
        if prov.gradient(x) is not None:
            checks.append(verify_gradient(prov, x))
        if prov.jacobian(x) is not None and prov.residual(x) is not None:
            checks.append(verify_jacobian(prov, x))
        if (prov.is_lsq and prov.gradient(x) is not None
                and prov.residual(x) is not None and prov.jacobian(x) is not None):
            checks.append(verify_lsq_identities(prov, x))
        if prov.hessian(x) is not None:
            checks.append(verify_hessian(prov, x))
        for c in checks:
            c["point"] = label
            records.append(c)
    # Checks that belong to one family and to no generic verifier (the NIST
    # provider's certified value, its two routes to the cost, and how much of
    # its battery survived). A provider without them adds nothing.
    extra = getattr(prov, "extra_records", None)
    if extra is not None:
        records.extend(extra())
    records.extend(_evidence(prov, records))
    return {"provider": prov.name, "git_sha": git_sha(),
            "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
            "records": records,
            "all_passed": bool(all(r["passed"] for r in records))}
