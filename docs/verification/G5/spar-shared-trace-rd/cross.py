"""Compare the two forward maps after full-wing orthogonalization."""

import json
import sys
from pathlib import Path

import numpy as np
from angle import remove


def load(work):
    cores = []
    shared = []
    for i in range(16):
        with np.load(work / f"map{i}.npz") as data:
            u = data["transform"]
            cores.append(u[:, :246])
            shared.append(u[:, 246:])
    return np.stack(cores), np.vstack(shared)


if __name__ == "__main__":
    a, x = load(Path(sys.argv[1]))
    b, y = load(Path(sys.argv[2]))
    if not np.array_equal(a, b):
        raise ValueError("forward cores differ")
    e = remove(y, a)
    e -= x @ (x.T @ e)
    sine = float(np.linalg.norm(e, ord=2))
    print(json.dumps({"shared_sine": sine, "verified": sine <= 1e-6}, allow_nan=False))
    raise SystemExit(not sine <= 1e-6)
