"""Distinguish a rounded right hand side from errors in the block solve."""

import json

import numpy as np
from measure import TAIL, rel
from recover import INSIDE, S, factor, local, matrix, solve

R = np.longdouble
assert np.finfo(R).nmant == 63


def extended(u):
    u = np.asarray(u, dtype=R)
    out = np.zeros_like(u)
    for i in range(7):
        k = matrix(i)
        sl = local(i)
        v = np.r_[u[sl], u[:S]]
        z = np.empty_like(v)
        for start in range(0, len(v), 128):
            block = slice(start, start + 128)
            z[block] = k[block].astype(R) @ v
        out[sl] = z[:INSIDE]
        out[:S] += z[INSIDE:]
    return out


def run():
    with np.load(TAIL / "tail16.npz") as src:
        u = src["u"]
        f = src["load"]
    with np.load(TAIL / "tail18.npz") as src:
        h = src["load"]
        assert np.array_equal(src["u"], u)
    g = extended(u)
    rhs = np.column_stack([g, g.astype(float), f, h])
    factors, border = factor()
    x = solve(factors, border, rhs.astype(float)).astype(R)
    assert np.array_equal(x[:, 0], x[:, 1])
    residual = rhs - extended(x)
    y = x + solve(factors, border, residual.astype(float))
    final = extended(y)
    error = x - u[:, None]
    projected = extended(error)
    result = {}
    norm = np.linalg.norm
    for i, label in enumerate(("extended", "rounded", "16", "18")):
        load = rhs[:, i]
        result[label] = {
            "load_difference": rel(load, g),
            "before_residual": float(norm(residual[:, i]) / norm(load)),
            "before_displacement": rel(x[:, i], u),
            "after_residual": rel(final[:, i], load),
            "after_displacement": rel(y[:, i], u),
            "after_difference_from_extended": rel(y[:, i], y[:, 0]),
            "condition_lower_estimate": float(
                norm(g) * norm(error[:, i]) / (norm(u) * norm(projected[:, i]))
            ),
        }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
