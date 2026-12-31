"""Check the support estimate against each transformed seam impulse."""

import json
import os
from pathlib import Path

import numpy as np
from scipy.linalg import solve_triangular


def check(folder):
    with np.load(folder / "main-coordinates.npz") as f:
        key = f["common"]
        index = np.full(20509, -1)
        index[key] = np.arange(len(key))
        rhs = np.eye(len(key))[:, 1169:]
        boundary = solve_triangular(f["root"], rhs)
    maxima = []
    for i in range(16):
        with np.load(folder / f"main{i}.npz") as f:
            d = f["d"]
            ids = index[f["ids"][len(d) :]]
            assert ids.min() >= 0
            local = solve_triangular(d, -(f["b"] @ boundary[ids]))
            maxima.append(np.max(abs(local), axis=0))
    peaks = np.stack(maxima)
    assert peaks.shape == (16, 1455) and np.isfinite(peaks).all()
    return {
        "row_min": peaks.min(axis=1).tolist(),
        "histogram": np.bincount((peaks > 1e-12).sum(axis=0), minlength=17).tolist(),
    }


if __name__ == "__main__":
    print(json.dumps(check(Path(os.environ["PGFIRST"])), indent=2, allow_nan=False))
