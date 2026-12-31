"""Halve the initial continuation increment, retaining the unloaded parent."""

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
from check_path import gather
from measure import rel
from polynomial import strip_coeff
from pressure import LOAD
from scales import compare, scale

OUT = Path(os.environ["JET_REDUCE"])


def direct(pool, state, load, *, matrix=False):
    s, g = load
    field, det, orient = gather(pool, stages.strip, (state, matrix, s), 2)
    f = s * g + field[:, 1]
    return field[:, 0] - f, f, float(det), float(orient)


def search(pool, pair, load, previous):
    u, h = pair
    r, slope = previous
    s, gravity = load
    alpha = 2.0 ** (-np.arange(12))
    power = alpha[None, :] ** np.arange(4)[:, None]
    c, det, area = gather(pool, strip_coeff, (u, h, power), 7)
    residual = c[:, :4] @ power - s * (c[:, 4:] @ power[:3] + gravity[:, None])
    bounds = r @ r + 2e-4 * alpha * slope
    line = []
    fallback = False
    for j, a in enumerate(alpha):
        v = residual[:, j]
        if not fallback and (v @ v > bounds[j] or det[j] <= 0 or area[j] <= 0):
            continue
        q = u + a * h
        real, f, d, o = direct(pool, q, load)
        line.append({"alpha": float(a), "difference": rel(v, real), "det": d, "orientation": o})
        if d > 0 and o > 0 and real @ real <= bounds[j]:
            return line, (q, real, f)
        fallback = True
    return line, None


def run(pool):
    start = perf_counter()
    with np.load(LOAD / "solution.npz") as src:
        gravity = src["rhs"][84051:, 0].astype(float)
        rhs = src["rhs"][84051:, 4].astype(float)
    d = scale(True)
    tangent = recover.solve(*recover.factor(), rhs)
    result = {"parent_linear": compare(d, recover.action(tangent) - rhs, rhs), "attempts": []}
    for n in (8, 16, 32):
        s = 1 / n
        load = (s, gravity)
        u = s * tangent
        short = 0
        history = []
        attempt = {"multiplier": s, "steps": history}
        result["attempts"].append(attempt)
        for step in range(5):
            r, f, det, area = direct(pool, u, load, matrix=True)
            assert min(det, area) > 0
            h = solve_trial.correction(-r)
            action = solve_trial.apply(h)
            slope = action @ r
            assert slope < 0
            rec = {
                "before": compare(d, r, f),
                "linear": compare(d, r + action, r),
                "correction": compare(1 / d, h, u),
            }
            line, chosen = search(pool, (u, h), load, (r, slope))
            rec["line"] = line
            history.append(rec)
            if chosen is None:
                attempt["stop"] = "line search"
                break
            u, v, b = chosen
            a = line[-1]["alpha"]
            rec.update(
                after=compare(d, v, b), full=rel(v + b, b / s), elapsed_s=perf_counter() - start
            )
            np.save(OUT / f"trial{n}-{step}.npy", u)
            print(n, step, rec, flush=True)
            (OUT / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
            short = short + 1 if a <= 0.25 else 0
            if short == 2:
                attempt["stop"] = "two short corrections"
                break
            if rec["after"][0] <= 1e-10:
                attempt["stop"] = "force threshold"
                break
        else:
            attempt["stop"] = "five corrections"
        (OUT / "result.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
        if attempt["stop"] == "force threshold":
            break


if __name__ == "__main__":
    with (
        patch.object(stages, "OUT", OUT),
        patch.object(solve_trial, "OUT", OUT),
        ProcessPoolExecutor(max_workers=4) as executor,
    ):
        run(executor)
