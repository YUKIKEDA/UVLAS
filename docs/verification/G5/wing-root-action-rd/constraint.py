"""Remove exactly 67 directions in each spatial component."""

import json
import sys
from pathlib import Path

import mesh
import numpy as np
from angle import remove
from scipy.linalg import block_diag
from shared import lift
from volume import extract


def reconstruct(chosen, work, reverse):
    def selected(_, direction):
        ids, data = extract(chosen / f"{direction}.chosen", 768)
        src = np.zeros((1976, 468))
        src[ids] = data
        return np.vstack([np.zeros((104, 468)), np.linalg.qr(src, mode="reduced")[0]]), None

    core, x, _ = lift(work, reverse, selected)
    q = np.linalg.qr(remove(x, core), mode="reduced")[0]
    return core, np.linalg.qr(remove(q, core), mode="reduced")[0]


def calculate(chosen, work, out, reverse, prior):
    cores, x = reconstruct(chosen, work, reverse)
    u = np.column_stack((cores[0], x[:1270]))
    if not reverse:
        with np.load(chosen / "map0.npz") as f:
            assert np.array_equal(f["transform"], u)
    with np.load(chosen / "2.npz") as f:
        ids = f["keys"] // 3072 == 8
        vol = f["q"][ids] @ u[620:945]
        keys = f["keys"][ids] % 3072
    tags = np.r_[keys, 3072:3100]
    keys, allowed = extract(out / "allowed.txt", 768)
    values = np.zeros((len(tags), 9))
    assert np.all(np.isin(keys, tags))
    values[np.searchsorted(tags, keys)] = allowed
    q, r = np.linalg.qr(values)
    cell = block_diag(vol, np.eye(28))
    rejected = cell - q @ (q.T @ cell)
    _, s, v = np.linalg.svd(rejected, full_matrices=True)
    keep = v[67:].T
    cut = v[:67].T
    if not reverse:
        active = np.r_[12576 + np.r_[0:246, 3936:4404], mesh.SKIN[1:5, 0:7, 0].ravel()]
        np.savez(out / "transform.npz", ids=active, keep=keep)
    removed = x @ cut[246:714]
    removed[:1270] += cores[0] @ cut[:246]
    columns = np.linalg.qr(np.vstack((removed, cut[714:])))[0]
    ratio = float(np.linalg.cond(keep))
    old = max(prior[k] for k in ("chord", "bond", "root", "seam")) * np.sqrt(len(keep))
    stats = {
        "last": s[66],
        "next": s[67],
        "kernel_condition": np.linalg.cond(r),
        "old_bound": old,
        "cell_error": np.max(abs(rejected @ keep)),
        "condition_bound": ratio * prior["condition"],
        "bytes": keep.nbytes + len(keep) * 8,
    }
    return columns, stats


def run(chosen, work, out):
    prior = json.loads(Path("../spar-shared-trace-rd/modular.json").read_text())
    (a, one), (b, two) = (
        calculate(chosen, work, out, i, trial["orthogonal"])
        for i, trial in enumerate(prior["results"])
    )
    delta = np.linalg.norm(a - b @ (b.T @ a), ord=2)
    lower = max(0.0, delta - prior["angle"]["upper"])
    upper = delta + prior["angle"]["upper"]
    ok = upper <= 1e-6 and all(
        max(s["old_bound"], s["cell_error"]) <= 1e-9 and s["condition_bound"] <= 1e8
        for s in (one, two)
    )
    return {
        "forward": one,
        "reverse": two,
        "delta": delta,
        "lower": lower,
        "upper": upper,
        "passed": bool(ok),
    }


if __name__ == "__main__":
    results = run(*map(Path, sys.argv[1:]))
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(not results["passed"])
