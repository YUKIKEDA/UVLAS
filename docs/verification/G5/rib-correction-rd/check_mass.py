"""Compare the sampled velocity spaces before squaring the singular values."""

import json
import sys
from pathlib import Path

import numpy as np
import trial
from shape import basis, corrected, points


def summary(s, n):
    tol = n * np.finfo(float).eps * s[0]
    return {
        "rank": int(np.sum(s > tol)),
        "threshold": float(tol),
        "extremes": s[[0, -1]].tolist(),
        "smallest": s[-12:].tolist(),
    }


def inspect(path, order):
    data = np.array(list(points(order)))
    pts, vol = data[:, :3], data[:, 3]
    shape = corrected(pts, basis(path))
    state = np.r_[0.12, 0.0004, -0.0003, 1e-8 * np.sin(np.arange(1, 673))]
    v = trial.fields(pts, shape, state)[1]
    weights = np.sqrt(2700 * vol)
    U, s, _ = np.linalg.svd(shape[:, 0] * weights[:, None], full_matrices=False)
    local = summary(s, len(pts))
    q = U[:, : local["rank"]]
    targets = weights[:, None] * v.reshape(len(pts), 9)
    r = (targets - q @ (q.T @ targets)).reshape(-1, 3)
    remaining = summary(np.linalg.svd(r, compute_uv=False), len(r))
    return {
        "order": order,
        "points": len(pts),
        "internal": local,
        "remaining": remaining,
        "rank": 3 * local["rank"] + remaining["rank"],
    }


if __name__ == "__main__":
    path = Path(sys.argv[1])
    diagnostics = [inspect(path, n) for n in (6, 11)]
    result = trial.run(path, 11)
    print(json.dumps({"diagnostics": diagnostics, "comparison": result}, indent=2, allow_nan=False))
    raise SystemExit(not (result["verified"] and result["detected"]))
