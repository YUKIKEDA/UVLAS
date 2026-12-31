"""Take bounded Newton trials using strip condensation and the original residual."""

import json
import sys
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

import numpy as np
from material import OUT as SHELL
from measure import rel
from pressure import LOAD
from pressure import OUT as PRESSURE
from recover import INSIDE, S, local
from scipy.linalg import lu_factor, lu_solve
from tangent import OUT, strip


def matrix(row):
    return np.load(OUT / f"k{row}.npy", mmap_mode="r")


def apply(u):
    out = np.zeros_like(u)
    for row in range(7):
        w = matrix(row) @ np.r_[u[local(row)], u[:S]]
        out[local(row)] = w[:INSIDE]
        out[:S] += w[INSIDE:]
    return out


def correction(rhs):
    schur = np.zeros((S, S))
    x = np.zeros_like(rhs)
    b = rhs[:S].copy()
    for row in range(7):
        a = matrix(row)
        factor = lu_factor(a[:INSIDE, :INSIDE])
        bridge = lu_solve(factor, a[:INSIDE, INSIDE:])
        x[local(row)] = lu_solve(factor, rhs[local(row)])
        schur += a[INSIDE:, INSIDE:] - a[INSIDE:, :INSIDE] @ bridge
        b -= a[INSIDE:, :INSIDE] @ x[local(row)]
        np.save(OUT / f"b{row}.npy", bridge)
    x[:S] = lu_solve(lu_factor(schur), b)
    for row in range(7):
        x[local(row)] -= np.load(OUT / f"b{row}.npy") @ x[:S]
    return x


def evaluate(pool, u, gravity, *, tangent):
    out = np.zeros((14886, 2))
    det = orientation = np.inf
    duration = 0
    for row, (v, d, o, t) in enumerate(pool.map(strip, [(i, u, tangent) for i in range(7)])):
        out[local(row)] = v[:INSIDE]
        out[:S] += v[INSIDE:]
        det = min(det, d)
        orientation = min(orientation, o)
        duration += t
    load = out[:, 1] + gravity
    residual = out[:, 0] - load
    info = {
        "relative": rel(out[:, 0], load),
        "minimum_det": det,
        "orientation": orientation,
        "sum_strip_s": duration,
    }
    assert np.isfinite(residual).all()
    return residual, info


def validate(d, r, gravity):
    elastic = np.load(SHELL / "tail.npz")["load"]
    pressure = np.load(PRESSURE / "tail.npz")["out"]
    expected = elastic[:, 3] - pressure[:, 4]
    return {
        "residual": rel(r, elastic[:, 2] - pressure[:, 3] - gravity),
        "tangent": rel(apply(d), expected),
        "omit_pressure": rel(apply(d) + pressure[:, 4], expected),
    }


def trial(pool, steps):
    start = perf_counter()
    with np.load(LOAD / "solution.npz") as src:
        u, d = src["q"][84051:, [4, 0]].T
        gravity = src["rhs"][84051:, 0].astype(float)
    history = []
    for step in range(steps):
        r, rec = evaluate(pool, u, gravity, tangent=True)
        assert rec["orientation"] > 0 and rec["minimum_det"] > 0
        if not step:
            rec["check"] = validate(d, r, gravity)
        solve = perf_counter()
        x = correction(-r)
        applied = apply(x)
        rec["solve_s"] = perf_counter() - solve
        rec["linear_residual"] = rel(applied, -r)
        rec["correction"] = float(np.linalg.norm(x) / np.linalg.norm(u))
        rec["line"] = []
        slope = float(applied @ r)
        assert slope < 0
        for j in range(12):
            alpha = 2.0 ** (-j)
            v = u + alpha * x
            next_r, check = evaluate(pool, v, gravity, tangent=False)
            rec["line"].append(check)
            if (
                check["minimum_det"] > 0
                and check["orientation"] > 0
                and next_r @ next_r <= r @ r + 2e-4 * alpha * slope
            ):
                rec["alpha"] = alpha
                u = v
                np.save(OUT / f"trial{step}.npy", u)
                break
        rec["elapsed_s"] = perf_counter() - start
        history.append(rec)
        print(json.dumps(rec, allow_nan=False), flush=True)
        (OUT / "history.json").write_text(json.dumps(history, indent=2, allow_nan=False) + "\n")
        if "alpha" not in rec:
            break


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=4) as executor:
        trial(executor, int(sys.argv[3]))
