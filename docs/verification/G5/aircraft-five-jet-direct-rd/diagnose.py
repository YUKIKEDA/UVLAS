"""Separate the tangent solve, physical integration and storage of the trial."""

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import actual
import numpy as np
import solve_trial
import stages
from actual import R
from measure import rel
from pressure import LOAD
from recover import INSIDE, S, local
from reduce_step import OUT as PREVIOUS

STEP = 1 / 32
OUT = Path(os.environ["JET_DIRECT"])


def direct(pool, u, g, *, matrix=False, extended=True):
    if extended:
        jobs = pool.map(actual.strip, [(i, u) for i in range(7)])
    else:
        jobs = pool.map(stages.strip, [(i, u.astype(float), matrix, STEP) for i in range(7)])
    field = np.zeros((len(u), 2), dtype=R if extended else float)
    det = area = np.inf
    for row, (v, d, o, *_) in enumerate(jobs):
        field[local(row)] = v[:INSIDE]
        field[:S] += v[INSIDE:]
        det = min(det, d)
        area = min(area, o)
    f = STEP * g + field[:, 1] * (STEP if extended else 1.0)
    return field[:, 0] - f, f, {"det": det, "orientation": area, "residual": rel(field[:, 0], f)}


def apply(h):
    out = np.zeros_like(h, dtype=R)
    for i in range(7):
        mat = solve_trial.matrix(i)
        v = np.r_[h[local(i)], h[:S]].astype(R)
        y = mat @ v
        out[local(i)] = y[:INSIDE]
        out[:S] += y[INSIDE:]
    return out


def save(result, start):
    result["elapsed_s"] = perf_counter() - start
    (OUT / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def run(pool):
    start = perf_counter()
    g = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    u = np.load(PREVIOUS / "trial32-4.npy").astype(R)
    r, f, initial = direct(pool, u, g)
    result = {"start": initial, "steps": []}
    print(initial, flush=True)
    for step in range(3):
        rf, _, info = direct(pool, u, g, matrix=True, extended=False)
        if step == 0:
            result["start_float"] = info
            result["start_difference"] = float(np.linalg.norm(rf - r) / np.linalg.norm(f))
        h = solve_trial.correction(-r.astype(float)).astype(R)
        action = apply(h)
        first = rel(action, -r)
        h += solve_trial.correction((-r - action).astype(float))
        action = apply(h)
        slope = action @ r
        assert slope < 0
        rec = {
            "linear": first,
            "improved": rel(action, -r),
            "correction": float(np.linalg.norm(h) / np.linalg.norm(u)),
            "line": [],
        }
        result["steps"].append(rec)
        for j in range(12):
            a = 2.0 ** (-j)
            v = u + a * h
            t, b, item = direct(pool, v, g)
            rec["line"].append(item)
            if min(item["det"], item["orientation"]) > 0 and t @ t <= r @ r + 2e-4 * a * slope:
                rec["alpha"] = a
                rec["ratio"] = float(np.linalg.norm(t) / np.linalg.norm(r))
                u, r, f = v, t, b
                np.save(OUT / f"state{step}.npy", u)
                break
        save(result, start)
        print(rec, flush=True)
        if "alpha" not in rec or rec["line"][-1]["residual"] <= 1e-10:
            break
        if step and max(0.5 - rec["ratio"], 0.5 - result["steps"][-2]["ratio"]) <= 0:
            break
    projected = u.astype(float)
    b, _, result["rounded"] = direct(pool, projected, g)
    y, _, result["double"] = direct(pool, projected, g, extended=False)
    result["storage_difference"] = float(np.linalg.norm(b - r) / np.linalg.norm(f))
    result["evaluation_difference"] = float(np.linalg.norm(y - b) / np.linalg.norm(f))
    save(result, start)


if __name__ == "__main__":
    with (
        patch.object(stages, "OUT", OUT),
        patch.object(solve_trial, "OUT", OUT),
        ProcessPoolExecutor(max_workers=4) as workers,
    ):
        run(workers)
