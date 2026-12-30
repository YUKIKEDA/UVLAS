"""Evaluate the preregistered convergence gates without fitting either discretization."""

import json
from itertools import pairwise
from pathlib import Path

import numpy as np


def difference(x, y):
    a, b = np.array(x["tip"]), np.array(y["tip"])
    return {
        "tip": (np.linalg.norm(a - b, axis=1) / np.linalg.norm(b, axis=1)).tolist(),
        "stiffness": abs(np.array(x["stiffness"]) / y["stiffness"] - 1).tolist(),
    }


def maximum(row):
    return max(max(v) for v in row.values())


def run(c, r):
    rows = r["rows"]
    all_runs = [*rows, c["coarse"], c["fine"]]
    trace = float(np.max(abs(np.array(r["trace"]) - c["trace"])))
    residual = max(max(row["residual"]) for row in all_runs)
    locked = min(np.min(np.array(row["locked"]) / row["stiffness"]) for row in all_runs)
    positive = min(min(row["stiffness"]) for row in all_runs)
    changes = [difference(a, b) for a, b in pairwise(rows)]
    quad = difference(c["coarse"], c["fine"])
    delta = difference(c["fine"], rows[-1])
    monotone = all(
        np.all(np.array(b["stiffness"]) <= 1.0001 * np.array(a["stiffness"]))
        for a, b in pairwise(rows[:4])
    )
    valid = (
        trace <= 1e-11
        and residual <= 1
        and locked >= 1.05
        and positive > 0
        and monotone
        and max(maximum(quad), maximum(changes[-1])) <= 1e-4
    )
    converged = bool(valid and max(maximum(q) for q in changes[1:3]) <= 0.01)
    return {
        "trace": trace,
        "residual": residual,
        "locked_min": float(locked),
        "positive_min": positive,
        "monotone": monotone,
        "reference_changes": changes,
        "candidate_quadrature": quad,
        "candidate_difference": delta,
        "verified": bool(valid),
        "reference_converged": converged,
        "matched": converged and maximum(delta) <= 0.05,
    }


if __name__ == "__main__":
    result = run(
        json.loads(Path("candidate.json").read_text()), json.loads(Path("solid.json").read_text())
    )
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["matched"])
