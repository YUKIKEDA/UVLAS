"""Measure both weak directions in one mass metric, before operator comparisons."""

import json
import os
from pathlib import Path

import numpy as np


def metrics():
    folder = Path(os.environ["PRODUCT"])
    with (
        np.load(folder / "pg/main-coordinates.npz") as new,
        np.load(Path(os.environ["PREVIOUS"]) / "main-coordinates.npz") as old,
    ):
        assert np.array_equal(new["common"], old["common"])
        x = np.column_stack([old["x"][:, 1], new["x"][:, 1]])
        shared = new["common"]
        v = new["root"] @ x[shared]
        parts = [v]
    for i in range(16):
        with np.load(folder / f"pg/main{i}.npz") as data:
            ids, d, b = data["ids"], data["d"], data["b"]
            n = len(d)
            t = d @ x[ids[:n]] + b @ x[ids[n:]]
            parts.append(t)
    basis = np.vstack(parts)
    gram = basis.T @ basis
    norm = np.sqrt(np.diag(gram))
    overlap = abs(gram[0, 1]) / norm.prod()
    assert 0 <= overlap <= 1 + 1e-13
    return {
        "norm": norm.tolist(),
        "overlap": overlap,
        "distance": np.linalg.norm(
            basis[:, 0] / norm[0] - np.sign(gram[0, 1]) * basis[:, 1] / norm[1]
        ),
    }


if __name__ == "__main__":
    print(json.dumps(metrics(), indent=2, allow_nan=False))
