"""Compose compressed trial operators without reconstructing the old coordinates."""

import json
import os
from pathlib import Path

import numpy as np
from factor import OUT
from modes import factor
from scipy.linalg import solve_triangular

PG = Path(os.environ["PGFIRST"])


def right(a, r):
    return solve_triangular(r, a.T, trans="T").T


def permutation(ids, keys):
    p = np.argsort(ids)
    order = p[np.searchsorted(ids[p], keys)]
    assert np.array_equal(ids[order], keys)
    return order


def apply():
    with np.load(PG / "main-coordinates.npz") as src:
        y, common, root = src["y"], src["common"], src["root"]
    source = factor("main")
    j = right(source["root"][:, permutation(source["common"], common)], root)
    del source
    s = y[common]
    work = np.zeros((3, 3))
    output = np.zeros_like(y)
    stored = peak = j.nbytes
    rows = []
    for i in range(16):
        with np.load(PG / f"main{i}.npz") as data, np.load(OUT / f"main{i}.npz") as raw:
            d, b, keys = data["d"], data["b"], data["ids"]
            n = len(d)
            ids = keys[:n]
            assert np.array_equal(raw["ids"][n:], keys[n:])
            h = right(raw["d"][:, permutation(raw["ids"][:n], ids)], d)
            diff = np.zeros((n, len(common)))
            diff[:, permutation(common, keys[n:])] = raw["b"] - h @ b
            f = right(diff, root)
        local = h @ y[ids]
        part = f @ s
        v = local + part
        work += v.T @ v
        output[ids] = h.T @ v
        output[common] += f.T @ v
        rows.append(np.linalg.norm(part, axis=0).tolist())
        stored += h.nbytes + f.nbytes
        peak = max(peak, j.nbytes + h.nbytes + f.nbytes)
        del h, f
    t = j @ s
    work += t.T @ t
    output[common] += j.T @ t
    assembled = y.T @ output
    target = y.T @ y
    ratio = max(
        np.max(abs(val - target) / (1e-9 + 1e-5 * abs(target))) for val in [assembled, work]
    )
    delta = abs(assembled - work).max()
    error = np.linalg.norm(output - y, axis=0)
    output[common] = 0
    mutation = np.linalg.norm(output - y, axis=0)
    assert mutation[1] > 1e-8
    return {
        "target": target,
        "direct": work,
        "assembled": assembled,
        "ratio": ratio,
        "delta": delta,
        "norm_error": error,
        "passed": bool(max(error) <= 1e-8 and delta <= 1e-8 and ratio <= 1),
        "without_shared": mutation,
        "private_from_shared": rows,
        "retained": stored,
        "one_strip": peak,
    }


if __name__ == "__main__":
    print(json.dumps(apply(), indent=2, allow_nan=False, default=lambda a: a.tolist()))
