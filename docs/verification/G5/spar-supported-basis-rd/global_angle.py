"""A lower bound for the largest principal angle of the two global spaces."""

import json
import sys
from pathlib import Path

import numpy as np
from first import projected
from scipy.linalg import solve_triangular
from traces import null, traces


def compare(work):
    # Keep every original column when projecting the reversed tip modes.
    gram = np.zeros((390, 390))
    for row in range(16):
        with np.load(work / f"strip{row}.npz") as data:
            local = np.linalg.qr(data["core"], mode="reduced")[0]
        with np.load(work / f"map{row}.npz") as data:
            ids = data["ids"]
            shared = np.zeros((1270, 390))
            shared[:, ids[ids >= 4014] - 4014] = data["transform"][:, ids >= 4014]
        shared -= local @ (local.T @ shared)
        gram += shared.T @ shared
    _, b, t = traces(work, 15)
    v = projected(work, 15)[0]
    reverse = v @ null(np.vstack([b @ v, t @ v])[::-1], 324)[0]
    q = np.linalg.qr(reverse, mode="reduced")[0]
    core = local.T @ q
    overlap = solve_triangular(np.linalg.cholesky(gram), shared.T @ q, lower=True)
    diff = np.eye(324) - core.T @ core - overlap.T @ overlap
    limit = float(np.sqrt(max(0, np.linalg.eigvalsh(diff)[-1])))
    return {"original": 4404, "reversed": 324, "sine_lower": limit}


if __name__ == "__main__":
    print(json.dumps(compare(Path(sys.argv[1])), indent=2, allow_nan=False))
