"""Decompose the nonlinear residual in the first parent-tangent load step."""

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
import recover
import solve_trial
import stages
from measure import rel
from pressure import LOAD
from recover import INSIDE, S, local
from scales import compare, scale

OUT = Path(os.environ["JET_PARENT"])
STEP = 0.25


def evaluate(pool, u, g, *, matrix=False):
    out = np.zeros((len(u), 2))
    det = orientation = np.inf
    for i, (v, d, o, _) in enumerate(
        pool.map(stages.strip, [(j, u, matrix, STEP) for j in range(7)])
    ):
        out[local(i)] = v[:INSIDE]
        out[:S] += v[INSIDE:]
        det = min(det, d)
        orientation = min(orientation, o)
    load = out[:, 1] + STEP * g
    return (
        out[:, 0] - load,
        load,
        {"full": rel(out[:, 0], load / STEP), "det": det, "orientation": orientation},
    )


def run(pool):
    start = perf_counter()
    with np.load(LOAD / "solution.npz") as src:
        rhs = src["rhs"][84051:, 4].astype(float)
        gravity = src["rhs"][84051:, 0].astype(float)
    d = scale(True)
    u = STEP * recover.solve(*recover.factor(), rhs)
    np.save(OUT / "predict.npy", u)
    error = recover.action(u) - STEP * rhs
    history = {"linear": compare(d, error, STEP * rhs), "steps": []}
    for step in range(4):
        r, f, rec = evaluate(pool, u, gravity, matrix=True)
        assert rec["orientation"] > 0 and rec["det"] > 0
        if not step:
            rec["parent_linear"] = compare(d, error, f)
            rec["parent_nonlinear"] = compare(d, r - error, f)
        rec["residual"] = compare(d, r, f)
        h = solve_trial.correction(-r)
        k = solve_trial.apply(h)
        rec["linear"] = compare(d, r + k, r)
        rec["correction"] = compare(1 / d, h, u)
        slope = float(k @ r)
        assert slope < 0
        rec["line"] = []
        for j in range(12):
            a = 2.0 ** (-j)
            trial = u + a * h
            v, b, check = evaluate(pool, trial, gravity)
            check["residual"] = compare(d, v, b)
            rec["line"].append(check)
            if check["det"] > 0 and check["orientation"] > 0 and v @ v <= r @ r + 2e-4 * a * slope:
                rec["alpha"] = a
                rec["shortening"] = compare(d, (1 - a) * r, b)
                rec["solve"] = compare(d, a * (r + k), b)
                rec["nonlinear"] = compare(d, v - r - a * k, b)
                u = trial
                np.save(OUT / f"trial{step}.npy", u)
                break
        rec["elapsed_s"] = perf_counter() - start
        history["steps"].append(rec)
        print(rec, flush=True)
        (OUT / "history.json").write_text(json.dumps(history, indent=2, allow_nan=False) + "\n")
        if "alpha" not in rec:
            break


if __name__ == "__main__":
    with (
        patch.object(stages, "OUT", OUT),
        patch.object(solve_trial, "OUT", OUT),
        ProcessPoolExecutor(max_workers=4) as pool,
    ):
        run(pool)
