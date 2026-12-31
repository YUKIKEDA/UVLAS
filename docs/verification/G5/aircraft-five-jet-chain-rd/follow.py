"""Retain converged parents only; scale both external loads together."""

import json
import os
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import numpy as np
import solve_trial
import stages
from balance_pair import LOAD, solve
from paired import OUT, add, residual

RUN = Path(os.environ["JET_CHAIN"])


def acceptable(info):
    return min(info["det"], info["orientation"]) > 0


def settle(pool, g, guess, trial):
    step = trial["end"] / 128
    r, f, info = residual(pool, guess, g, step)
    trial["predict"] = info
    if not acceptable(info):
        return "invalid predictor", None
    history = trial["corrections"] = []
    while info["residual"] > 1e-10:
        if len(history) >= 8:
            return "eight corrections", None
        h, action, errors = solve(pool, guess, g, -r, step)
        record = {"linear": errors, "line": []}
        history.append(record)
        slope = action @ r
        if errors[-1] > 1e-12:
            return "linear tolerance", None
        if slope >= 0:
            return "not descent", None
        for j in range(12):
            a = 2.0 ** (-j)
            v = add(guess, a * h)
            t, b, item = residual(pool, v, g, step)
            record["line"].append(item)
            if acceptable(item) and t @ t <= r @ r + 2e-4 * a * slope:
                record["alpha"] = a
                guess, r, f, info = v, t, b, item
                break
        print(trial["end"], len(history), record, flush=True)
        if "alpha" not in record:
            return "no decrease", None
    return "accepted", (guess, f)


def save(data):
    path = RUN / "progress.tmp"
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    path.replace(RUN / "result.json")


def follow(pool):
    g = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    root = json.loads((OUT / "result.json").read_text())
    assert (
        root["steps"][-1]["line"][-1]["residual"] <= 1e-10 and root["predict_linear"][-1] <= 1e-12
    )
    u = np.load(OUT / f"state{len(root['steps']) - 1}.npy")
    h = add(np.load(OUT / "predict.npy"), -u)
    step = 4
    parent = 4
    result = {"parent": parent, "trials": []}
    start = perf_counter()
    for _ in range(128):
        trial = {"parent": parent, "end": parent + step}
        result["trials"].append(trial)
        trial["status"], accepted = settle(pool, g, add(u, h), trial)
        if accepted is None:
            if step == 1:
                result["stop"] = "minimum increment"
            else:
                step //= 2
                h = h * 0.5
        else:
            u, f = accepted
            parent += step
            result["parent"] = parent
            np.save(RUN / f"state{parent}.npy", u)
            if parent == 128:
                result["stop"] = "full load"
            else:
                trial["elapsed_s"] = perf_counter() - start
                save(result)
                h, _, errors = solve(pool, u, g, f, parent / 128)
                trial["predict_next"] = errors
                if errors[-1] > 1e-12:
                    result["stop"] = "parent tangent"
                else:
                    h = h * (step / parent)
        trial["elapsed_s"] = perf_counter() - start
        save(result)
        if "stop" in result:
            return
    result["stop"] = "trial limit"
    save(result)


if __name__ == "__main__":
    with (
        patch.object(stages, "OUT", RUN),
        patch.object(solve_trial, "OUT", RUN),
        ProcessPoolExecutor(max_workers=4) as pool,
    ):
        follow(pool)
