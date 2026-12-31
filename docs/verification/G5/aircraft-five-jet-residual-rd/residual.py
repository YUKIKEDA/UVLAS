"""Reapply the actual matrices in extended precision, refine once, and report by block."""

import json
import os
import sys
from pathlib import Path

import frontal
import numpy as np
import recover
import refinement
from combine import page
from linear_load import OUT as LOAD
from linear_load import solve_main

OUT = Path(os.environ["JET_RESIDUAL"])
R = np.longdouble
assert np.finfo(R).nmant == 63
CUT = [0, 96, 24123, 61623, 69687, 84051, 98937]


def action(q):
    f = np.zeros_like(q, dtype=R)
    for row in range(16):
        ids, _ = frontal.record(row)
        x = q[ids].astype(R)
        n = len(ids)
        for start in range(0, n, 192):
            sl = slice(start, min(start + 192, n))
            a = page(frontal.OUT / f"strip{row}.bin", n, sl)
            f[ids[sl]] += a.astype(R) @ x
        print(row, flush=True)
    f[84051:] = refinement.extended(q[84051:])
    return f


def solve():
    with np.load(LOAD / "solution.npz") as data:
        q = data["q"].astype(R)
        rhs = data["rhs"]
    before = action(q)
    np.save(OUT / "before.npy", before)
    error = (rhs - before).astype(float)
    dx = np.vstack([solve_main(error[:84051]), recover.solve(*recover.factor(), error[84051:])])
    improved = q + dx
    np.save(OUT / "improved.npy", improved)
    np.save(OUT / "after.npy", action(improved))


def metric(force, rhs):
    report = {}
    for start, stop, key in zip(
        CUT[:-1], CUT[1:], ("beam", "pg", "aux", "web", "rib", "tail"), strict=True
    ):
        norms = np.linalg.norm(rhs[start:stop], axis=0)
        assert np.min(norms) > 0 or key in {"web", "rib"}
        value = np.linalg.norm(force[start:stop], axis=0)
        report[key] = {
            "absolute": value.astype(float).tolist(),
            "relative": [
                float(x / n) if n > 0 else None for x, n in zip(value, norms, strict=True)
            ],
        }
    report["all"] = (
        (np.linalg.norm(force, axis=0) / np.linalg.norm(rhs, axis=0)).astype(float).tolist()
    )
    return report


def report():
    with np.load(LOAD / "solution.npz") as data:
        original = data["load"]
        rhs = data["rhs"]
    before = np.load(OUT / "before.npy")
    after = np.load(OUT / "after.npy")
    current = np.vstack([np.load(OUT / "parts-wing.npy"), before[84051:]])
    result = {
        "initial": metric(original - rhs, rhs),
        "roundoff": metric(original - before, rhs),
        "before": metric(before - rhs, rhs),
        "after": metric(after - rhs, rhs),
        "assembly": metric(current - before, rhs),
        "by_parts": metric(current - rhs, rhs),
    }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    if sys.argv[3] == "run":
        solve()
    else:
        report()
