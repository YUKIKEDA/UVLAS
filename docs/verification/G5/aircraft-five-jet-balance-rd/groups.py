"""Separate the residual by the support of each generalized component."""

import json

import numpy as np
from gravity_current import OUT
from pressure import LOAD


def run():
    with np.load(OUT / "state.npz") as data:
        r = data["residual"][:, 0]
        f = data["load"][:, 0]
    d = np.load(LOAD / "solution.npz")["q"][:, 0]
    cuts = [0, 96, 61623, 84051, 98937]
    result = {}
    for label, lo, hi in zip(
        ("beam", "skin", "vertical", "tail"), cuts[:-1], cuts[1:], strict=True
    ):
        rhs = float(np.linalg.norm(f[lo:hi]))
        norm = float(np.linalg.norm(r[lo:hi]))
        result[label] = {
            "load": rhs,
            "norm": norm,
            "relative": norm / rhs if rhs else None,
            "work_J": float(d[lo:hi] @ r[lo:hi]),
        }
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
