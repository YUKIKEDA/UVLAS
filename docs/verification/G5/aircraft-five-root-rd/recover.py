"""Reduce the admissible first-strip space and apply it to the assembled wing."""

import json
import sys
from pathlib import Path

import numpy as np
from assemble import run
from weak import rotate


def reduce(strip, whole, order):
    path = whole / f"early{order}.ech"
    last, other = map(int, path.with_suffix(".gap").read_text().split())
    m = np.zeros((1121, 1645))
    with path.open() as f:
        for i, line in enumerate(f):
            it = iter(line.split())
            for k, v in zip(it, it, strict=True):
                m[i, int(k)] = float(v)
    assert i + 1 == 1121
    transforms = []
    for p in range(5):
        with np.load(strip / f"coupled-{p}.npz") as f:
            transforms.append(f["r"])
    rotate(m[:, :1595], transforms)
    _, s, v = np.linalg.svd(m, full_matrices=True)
    # Discard the 22 coefficients which only serve to impose the line condition.
    q, r = np.linalg.qr(v[1121:, :1623].T)
    assert q.shape == (1623, 524)
    return q, {
        "last": last / 2**448,
        "remaining": other / 2**448,
        "ratio": other / last,
        "echelon_condition": s[0] / s[-1],
        "deleted_condition": np.linalg.cond(r),
    }


if __name__ == "__main__":
    strip, common, whole = map(Path, sys.argv[1:])
    bases, checks = zip(*(reduce(strip, whole, i) for i in range(2)), strict=True)
    data = run(strip, common, whole, bases)
    data["elimination"] = checks
    data["local_angle"] = np.linalg.norm(bases[0] - bases[1] @ (bases[1].T @ bases[0]), ord=2)
    data["pass"] &= all(d["ratio"] <= 1e-9 for d in checks)
    print(json.dumps(data, indent=2, allow_nan=False))
