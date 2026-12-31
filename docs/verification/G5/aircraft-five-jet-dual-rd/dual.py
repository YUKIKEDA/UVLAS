"""Compare merit changes for identical trial directions, without changing the solution."""

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import recover
from check_path import gather
from parent_step import OUT, STEP
from polynomial import strip_coeff
from pressure import LOAD
from refinement import extended
from scales import scale

ALPHA = np.r_[0.0, 2.0 ** (-np.arange(12))]
POWERS = ALPHA[None, :] ** np.arange(4)[:, None]
R = np.longdouble


def inspect(f, w, slope, eligible):
    squares = (f * w).sum(axis=0)
    assert min(squares) > 0
    rate = 2 * (slope @ w[:, 0]) / squares[0]
    norms = np.sqrt(squares / squares[0])
    selected = next(
        (
            float(a)
            for a, q, ok in zip(ALPHA, norms, eligible, strict=True)
            if a and ok and q * q <= 1 + 1e-4 * a * rate
        ),
        None,
    )
    return {"alpha": selected, "ratio": norms.astype(float).tolist(), "slope": float(rate)}


def solve(r, x):
    error = r - extended(x)
    ratio = np.linalg.norm(error, axis=0) / np.linalg.norm(r, axis=0)
    return ratio.astype(float).tolist(), error


def diagnose(factors, columns, eligible, d):
    f = columns @ POWERS
    slope = columns[:, 1]
    x = recover.solve(*factors, f).astype(R)
    initial, err = solve(f, x)
    refined = x + recover.solve(*factors, err.astype(float))
    final, _ = solve(f, refined)
    original = inspect(f, f, slope, eligible)
    diagonal = inspect(f, f / (d[:, None] ** 2), slope, eligible)
    first = inspect(f, x, slope, eligible)
    second = inspect(f, refined, slope, eligible)
    change = float(np.max(abs(np.array(first["ratio"]) / second["ratio"] - 1)))
    return {
        "original": original,
        "diagonal": diagonal,
        "dual": first,
        "refined": second,
        "linear_initial": initial,
        "linear_final": final,
        "max_change": change,
    }


def run():
    inputs = []
    history = json.loads((OUT / "history.json").read_text())
    g = STEP * np.load(LOAD / "solution.npz")["rhs"][84051:, 0].astype(float)
    u = np.load(OUT / "predict.npy")
    with ProcessPoolExecutor(max_workers=4) as pool:
        for i, rec in enumerate(history["steps"]):
            v = np.load(OUT / f"trial{i}.npy")
            h = (v - u) / rec["alpha"]
            coeff, det, orient = gather(pool, strip_coeff, (u, h, POWERS), 7)
            a = coeff[:, :4].copy()
            a[:, :3] -= STEP * coeff[:, 4:]
            a[:, 0] -= g
            inputs.append((a, (det > 0) & (orient > 0)))
            u = v
    d = scale(True)
    factors = recover.factor()
    for coeff, eligible in inputs:
        record = diagnose(factors, coeff, eligible, d)
        record["eligible"] = eligible.tolist()
        print(json.dumps(record, allow_nan=False), flush=True)


if __name__ == "__main__":
    run()
