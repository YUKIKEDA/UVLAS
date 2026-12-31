"""Test a direct two-word correction and form the next parent predictor."""

import json
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter
from unittest.mock import patch

import diagnose
import numpy as np
import solve_trial
import stages
from diagnose import LOAD, STEP
from paired import OUT, S, add, local, pair, project, real, residual, scatter


def solve(pool, u, g, rhs, step):
    with patch.object(diagnose, "STEP", step):
        diagnose.direct(pool, real(u), g, matrix=True, extended=False)
    h = np.zeros_like(u)
    errors = []
    delta = rhs
    for _ in range(3):
        h = add(h, pair(solve_trial.correction(delta.astype(float))))
        out = np.zeros_like(h)
        for i in range(7):
            v = np.r_[h[local(i)], h[:S]]
            scatter(out, i, project(solve_trial.matrix(i), v[:, None])[:, 0])
        delta = real(add(pair(rhs), -out))
        errors.append(float(np.linalg.norm(delta) / np.linalg.norm(rhs)))
        if errors[-1] <= 1e-12:
            break
    return h, real(out), errors


def run(pool):
    start = perf_counter()
    g = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    u = pair(np.load(diagnose.OUT / "state2.npy"))
    r, f, info = residual(pool, u, g, STEP)
    result = {"start": info, "steps": []}
    print(info, flush=True)
    for i in range(2):
        if info["residual"] <= 1e-10:
            break
        h, action, errors = solve(pool, u, g, -r, STEP)
        slope = action @ r
        assert slope < 0
        rec = {
            "linear": errors,
            "relative_update": float(np.linalg.norm(real(h)) / np.linalg.norm(real(u))),
            "line": [],
        }
        result["steps"].append(rec)
        for j in range(12):
            a = 2.0 ** (-j)
            v = add(u, a * h)
            t, b, item = residual(pool, v, g, STEP)
            rec["line"].append(item)
            if min(item["det"], item["orientation"]) > 0 and t @ t <= r @ r + 2e-4 * a * slope:
                rec["alpha"] = a
                u, r, f, info = v, t, b, item
                np.save(OUT / f"state{i}.npy", u)
                break
        print(rec, flush=True)
        if "alpha" not in rec or errors[-1] > 1e-12:
            break
    if (
        info["residual"] <= 1e-10
        and min(info["det"], info["orientation"]) > 0
        and all(s["linear"][-1] <= 1e-12 for s in result["steps"])
    ):
        h, _, errors = solve(pool, u, g, f, STEP)
        result["predict_linear"] = errors
        print(errors, flush=True)
        if errors[-1] <= 1e-12:
            np.save(OUT / "predict.npy", add(u, h))
    _, _, result["rounded"] = residual(pool, pair(real(u)), g, STEP)
    result["elapsed_s"] = perf_counter() - start
    (OUT / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(result["rounded"])


if __name__ == "__main__":
    with (
        patch.object(stages, "OUT", OUT),
        patch.object(solve_trial, "OUT", OUT),
        ProcessPoolExecutor(max_workers=4) as pool,
    ):
        run(pool)
