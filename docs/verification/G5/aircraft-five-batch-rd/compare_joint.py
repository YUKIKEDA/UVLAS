"""Use the measured Gramian for the update and original loads for all checks."""

import json
import os
from pathlib import Path

import numpy as np
from joint import metrics
from scipy.linalg import cho_solve, solve_triangular

OUT = Path(os.environ["BATCH"])


def compare():
    k0 = np.zeros((302, 302), dtype=np.longdouble)
    for i in range(16):
        with np.load(OUT / f"inner{i}.npz") as f:
            ind = f["cols"]
            k0[np.ix_(ind, ind)] += f["work"]
    with np.load(OUT / "selected16.npz") as f:
        u = f["basis"]
        g = u + f["defect"]
    k = np.asarray(np.tril(k0) + np.tril(k0, -1).T, dtype=float)
    ku = u.T @ g
    error = np.max(abs(ku - k))
    assert error <= 1e-8
    eye = np.eye(len(k))
    assert np.linalg.norm(u.T @ u - eye) <= 1e-12
    chol = np.linalg.cholesky(k)
    basis = solve_triangular(chol, u.T, lower=True, trans="T")
    other = g.T - ku.T @ u.T
    b = (basis - u.T - cho_solve((chol, True), other)).T
    h = eye + b.T @ u
    assert np.linalg.norm(h @ chol.T - eye) <= 1e-12
    out = {
        "asymmetry": np.linalg.norm(ku - ku.T),
        "initial_symmetry_passed": bool(np.linalg.norm(ku - ku.T) <= 1e-12),
        "pointwise_difference": error,
        "direct_asymmetry": float(np.linalg.norm(k0 - k0.T)),
        "bytes": u.nbytes + b.nbytes,
    }
    for n in (16, 18):
        with np.load(OUT / f"selected{n}.npz") as f:
            assert np.array_equal(u, f["basis"])
            before = f["defect"]
        load = (u + before) @ h
        diff = load + b @ (u.T @ load) - u
        along = u.T @ diff
        after = metrics(diff)
        out[n] = {
            "before": metrics(before),
            "after": after,
            "selected": metrics(along),
            "cross": metrics(diff - u @ along),
            "passed": bool(after["operator"] <= 1e-8),
        }
    return out


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
