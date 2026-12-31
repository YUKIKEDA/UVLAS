"""Use one transpose solve on the shared columns; verify the assembled energy."""

import json
import sys
from itertools import pairwise

import numpy as np
from batch import OUT, PG, POWER, REAL, solve


def combine(n):
    with np.load(OUT / "common.npz") as f:
        sizes = f["sizes"]
    with np.load(POWER / "selected16.npz") as src:
        u = src["basis"]
    total = np.zeros_like(u, dtype=REAL)
    shared = total[sizes[-1] :]
    work = np.zeros(302, dtype=REAL)
    same = []
    for i, (a, b) in enumerate(pairwise(sizes)):
        with np.load(OUT / f"q{n}-{i}.npz") as f:
            cols = f["cols"]
            total[a:b, cols] = f["private"]
            shared[:, cols] += f["shared"]
            work[cols] += f["work"]
        with np.load(OUT / f"single{n}-{i}.npz") as f:
            same.append(
                np.linalg.norm(
                    total[a:b, -1] - f["private"] * np.linalg.norm(u[:, -1].astype(REAL))
                )
            )
    with np.load(PG / "main-coordinates.npz") as f:
        shared[:] = solve(f["root"].astype(REAL), shared, transpose=True)
    error = np.max(abs(np.sum(u * total, axis=0) - work))
    single = np.linalg.norm(same)
    assert error <= 1e-8 and single <= 1e-8
    defect = (total - u).astype(float)
    np.savez(OUT / f"selected{n}.npz", basis=u, defect=defect)
    return {
        "work_error": float(error),
        "single_error": float(single),
        "work_min": float(work.min()),
        "work_max": float(work.max()),
        "private": int(sizes[-1]),
        "shared": len(shared),
    }


if __name__ == "__main__":
    print(json.dumps(combine(int(sys.argv[1])), indent=2, allow_nan=False))
