"""Check every inner product against independently transferred loads."""

import json
import sys
from itertools import pairwise

import numpy as np
from batch import OUT, PG, POWER, REAL, solve


def measure(n):
    with np.load(OUT / "common.npz") as f:
        sizes = f["sizes"]
    with np.load(POWER / "selected16.npz") as f:
        u = f["basis"]
    total = np.zeros_like(u, dtype=REAL)
    shared = total[sizes[-1] :]
    gram = np.zeros((302, 302), dtype=REAL)
    for i, (a, b) in enumerate(pairwise(sizes)):
        with np.load(OUT / f"q{n}-{i}.npz") as f, np.load(OUT / f"inner{n}-{i}.npz") as direct:
            cols = f["cols"]
            assert np.array_equal(cols, direct["cols"])
            total[a:b, cols] = f["private"]
            shared[:, cols] += f["shared"]
            gram[np.ix_(cols, cols)] += direct["work"]
    with np.load(PG / "main-coordinates.npz") as f:
        shared[:] = solve(f["root"].astype(REAL), shared, transpose=True)
    projected = np.zeros_like(gram)
    for i, (a, b) in enumerate(pairwise(sizes)):
        with np.load(OUT / f"inside{i}.npz") as nodes:
            selected = nodes["cols"][:-67]
        projected[selected] = u[a:b, selected].T.astype(REAL) @ total[a:b]
    projected[-67:] = u[-len(shared) :, -67:].T.astype(REAL) @ shared
    error = np.abs(projected - gram)
    assert np.isfinite(error).all()
    np.savez(OUT / f"selected{n}.npz", basis=u, defect=(total - u).astype(float))
    return {
        "pairs": error.size,
        "max_abs": float(error.max()),
        "direct_asymmetry": float(np.linalg.norm(gram - gram.T)),
        "by_transpose_asymmetry": float(np.linalg.norm(projected - projected.T)),
        "passed": bool(error.max() <= 1e-8),
    }


if __name__ == "__main__":
    print(json.dumps(measure(int(sys.argv[1])), indent=2, allow_nan=False))
