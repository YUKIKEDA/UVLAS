"""Apply one fixed update to all selected columns, keeping the cross terms."""

import json
import os
from pathlib import Path

import numpy as np
from scipy.linalg import cho_solve, solve_triangular

DEST = Path(os.environ["POWER"])


def metrics(a):
    return {
        "max_column": np.linalg.norm(a, axis=0).max(),
        "operator": np.linalg.norm(a, ord=2),
        "frobenius": np.linalg.norm(a),
    }


def joint():
    with np.load(DEST / "selected16.npz") as src:
        u = src["basis"]
        g = u + src["defect"]
    eye = np.eye(u.shape[1])
    gram = u.T @ u
    assert np.linalg.norm(gram - eye) <= 1e-12
    k = u.T @ g
    assert np.linalg.norm(k - k.T) <= 1e-12
    chol = np.linalg.cholesky(k)
    # W = I + U B^T. Never form W.
    b = solve_triangular(chol, u.T, lower=True, trans="T").T - cho_solve((chol, True), g.T).T
    h = eye + b.T @ u
    assert np.linalg.norm(h @ chol.T - eye) <= 1e-12
    out = {"basis": u.nbytes, "update": b.nbytes, "orthogonality": np.linalg.norm(gram - eye)}
    for n in [16, 18]:
        with np.load(DEST / f"selected{n}.npz") as src:
            assert np.array_equal(u, src["basis"])
            before = src["defect"]
        w = (u + before) @ h
        diff = w + b @ (u.T @ w) - u
        along = u.T @ diff
        out[n] = {
            "before": metrics(before),
            "after": metrics(diff),
            "selected": metrics(along),
            "cross": metrics(diff - u @ along),
        }
    return out


if __name__ == "__main__":
    print(json.dumps(joint(), indent=2, allow_nan=False))
