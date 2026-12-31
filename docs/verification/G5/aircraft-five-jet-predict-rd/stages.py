"""Use the predicted changes for four diagnostic load steps."""

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
import solve_trial
import tangent
from measure import rel
from predict import predict
from pressure import LOAD
from recover import INSIDE, S, local

OUT = Path(os.environ["JET_PREDICT"])


def strip(job):
    i, u, k, s = job
    original = tangent.fields

    def scaled(g, v, tangent):
        force, ext, d, o, a, c = original(g, v, tangent)
        return force, s * ext, d, o, a, s * c if tangent else None

    with patch.object(tangent, "fields", scaled), patch.object(tangent, "OUT", OUT):
        return tangent.strip((i, u, k))


def evaluate(pool, u, g, s, *, matrix=False):
    out = np.zeros((len(u), 2))
    det = orientation = np.inf
    for i, (v, d, o, _) in enumerate(pool.map(strip, [(j, u, matrix, s) for j in range(7)])):
        out[local(i)] = v[:INSIDE]
        out[:S] += v[INSIDE:]
        det = min(det, d)
        orientation = min(orientation, o)
    load = out[:, 1] + s * g
    return out[:, 0] - load, {
        "relative": rel(out[:, 0], load),
        "full": rel(out[:, 0], load / s),
        "det": det,
        "orientation": orientation,
    }


def run(pool):
    start = perf_counter()
    with np.load(LOAD / "solution.npz") as src:
        first = src["q"][84051:, 4]
        gravity = src["rhs"][84051:, 0].astype(float)
        rhs = src["rhs"][84051:, 4].astype(float)
    modes, errors = predict(pool, first, rhs)
    np.save(OUT / "predict.npy", modes)
    results = {
        "linear_residual": errors,
        "predict_s": perf_counter() - start,
        "full_trial": [],
        "steps": [],
    }
    for i in range(3):
        _, point = evaluate(pool, modes[:, : i + 1].sum(axis=1), gravity, 1)
        results["full_trial"].append(point)
    print(results, flush=True)

    def position(s):
        return modes @ np.array([s, s * s, s**3])

    u = np.zeros_like(first)
    for s in (0.25, 0.5, 0.75, 1.0):
        guess = u + position(s) - position(s - 0.25)
        r, info = evaluate(pool, guess, gravity, s, matrix=True)
        assert info["det"] > 0 and info["orientation"] > 0
        x = solve_trial.correction(-r)
        action = solve_trial.apply(x)
        slope = float(action @ r)
        assert slope < 0
        rec = {
            "load": s,
            "before": info,
            "linear_residual": rel(action, -r),
            "correction": float(np.linalg.norm(x) / np.linalg.norm(guess)),
            "line": [],
        }
        for j in range(12):
            a = 2.0 ** (-j)
            trial = guess + a * x
            f, check = evaluate(pool, trial, gravity, s)
            rec["line"].append(check)
            if check["det"] > 0 and check["orientation"] > 0 and f @ f <= r @ r + 2e-4 * a * slope:
                u = trial
                rec["alpha"] = a
                np.save(OUT / f"stage{int(4 * s)}.npy", u)
                break
        rec["elapsed_s"] = perf_counter() - start
        results["steps"].append(rec)
        print(rec, flush=True)
        (OUT / "result.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
        if "alpha" not in rec:
            break


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as workers, patch.object(solve_trial, "OUT", OUT):
        run(workers)
