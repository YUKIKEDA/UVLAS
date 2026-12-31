"""Distinguish small PG or auxiliary columns from almost cancelling subspaces."""

import json
import sys
from pathlib import Path

import numpy as np


def row(folder, i):
    with np.load(folder / "16" / f"main{i}.npz") as source:
        d = source["d"]
    with np.load(folder / "18" / f"main{i}.npz") as source:
        other = source["d"]
    norms = np.linalg.norm(d, axis=0)
    q = d / norms
    _, s, v = np.linalg.svd(q, full_matrices=False)
    k = len(d) - 456
    a, b = q[:, :k], q[:, k:]
    pair = [np.linalg.svd(t, compute_uv=False)[-1] ** 2 for t in (a, b)]
    mode = v[-1]
    return {
        "row": i,
        "aux": pair[0],
        "pg": pair[1],
        "mass_min": s[-1] ** 2,
        "aux_norm": np.linalg.norm(a @ mode[:k]),
        "pg_norm": np.linalg.norm(b @ mode[k:]),
        "sum16": np.linalg.norm(q @ mode),
        "same18": np.linalg.norm(other @ (mode / norms)),
    }


if __name__ == "__main__":
    print(json.dumps([row(Path(sys.argv[1]), i) for i in range(1, 16)], indent=2, allow_nan=False))
