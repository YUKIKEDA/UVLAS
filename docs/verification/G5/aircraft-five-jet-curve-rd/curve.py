"""Compare first and second order increments at a converged parent."""

import json
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import solve_trial
from diagnose import LOAD, STEP
from paired import OUT, S, add, local, pair, project, real, scatter, strip

WORK = Path(os.environ["JET_CURVE"])


def forces(u, step, g):
    field = np.zeros((len(u), 2, 2))
    d = o = np.inf
    for i in range(7):
        v, det, ori = strip((i, u))
        d = min(d, det)
        o = min(o, ori)
        scatter(field, i, v)
    f = add(add(pair(g), field[:, 1]), pair(step), True)
    r = add(field[:, 0], -f)
    info = {
        "residual_norm": float(np.linalg.norm(real(r))),
        "det": d,
        "orientation": o,
        "load_norm": float(np.linalg.norm(real(f))),
    }
    if step:
        info["relative"] = info["residual_norm"] / info["load_norm"]
    assert min(d, o) > 0
    return r, info


def solve_parent(rhs):
    h = np.zeros_like(rhs)
    delta = rhs
    errors = []
    for _ in range(3):
        with (
            patch.object(solve_trial, "OUT", WORK),
            patch.object(
                solve_trial, "matrix", lambda i: np.load(OUT / f"k{i}.npy", mmap_mode="r")
            ),
        ):
            h = add(h, pair(solve_trial.correction(real(delta).astype(float))))
            out = np.zeros_like(h)
            for i in range(7):
                v = np.r_[h[local(i)], h[:S]]
                scatter(out, i, project(solve_trial.matrix(i), v[:, None])[:, 0])
        delta = add(rhs, -out)
        errors.append(float(np.linalg.norm(real(delta)) / np.linalg.norm(real(rhs))))
        if errors[-1] <= 1e-12:
            break
    return h, errors


def run():
    u = np.load(OUT / "state0.npy")
    first = np.load(OUT / "predict.npy")
    h = add(first, -u)
    g = np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    result = {}
    zero, result["parent"] = forces(u, STEP, g)
    assert result["parent"]["relative"] <= 1e-10
    fwd, result["first"] = forces(first, 2 * STEP, g)
    back, result["back"] = forces(add(u, -h), 0, g)
    rhs = add(zero, -0.5 * add(fwd, back))
    b, errors = solve_parent(rhs)
    result["linear"] = errors
    if errors[-1] <= 1e-12:
        second = add(first, b)
        np.save(WORK / "second.npy", second)
        result["relative_size"] = float(np.linalg.norm(real(b)) / np.linalg.norm(real(h)))
        _, result["second"] = forces(second, 2 * STEP, g)
        result["ratio"] = result["second"]["relative"] / result["first"]["relative"]
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
