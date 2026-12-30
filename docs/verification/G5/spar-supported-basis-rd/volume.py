"""Build an orthonormal coefficient basis from the selected integer columns."""

import sys
from pathlib import Path

import numpy as np


def extract(path, bits, *, keep=False):
    unit = 1 << bits
    factors = {}
    with path.open() as file:
        for line in file:
            words = iter(map(int, line.split()))
            col = dict(zip(words, words, strict=True))
            peak = max(map(abs, col.values()))
            col = {i: ((x << bits) + peak // 2) // peak for i, x in col.items()}
            for j, old in factors.items():
                a = col.pop(j, 0)
                if not a:
                    continue
                for i, x in old.items():
                    if i != j:
                        y = col.get(i, 0) - ((a * x + (unit >> 1)) >> bits)
                        if y:
                            col[i] = y
                        else:
                            col.pop(i, None)
            key = max(col, key=lambda k: abs(col[k]))
            p = col[key]
            factors[key] = {i: ((x << bits) + p // 2) // p for i, x in col.items()}
    if keep:
        return factors
    keys = np.array(sorted({i for col in factors.values() for i in col}))
    slots = {i: j for j, i in enumerate(keys)}
    mat = np.zeros((len(keys), len(factors)))
    for j, col in enumerate(factors.values()):
        for i, x in col.items():
            mat[slots[i], j] = x / unit
    return keys, mat


def convert(work, idx):
    keys, a = extract(work / f"{idx}.vol", 256)
    high, b = extract(work / f"{idx}.vol", 448)
    residual = float(np.max(abs(a - b))) if np.array_equal(keys, high) else np.inf
    q, r = np.linalg.qr(b)
    err = (
        np.linalg.norm(a - q @ (q.T @ a)) / np.linalg.norm(a)
        if np.array_equal(keys, high)
        else np.inf
    )
    if err > 1e-10:
        raise ValueError((idx, residual, err))
    np.savez(work / f"{idx}.npz", keys=keys, q=q)
    print(idx, len(keys), len(r), np.linalg.cond(r), residual, err, flush=True)


if __name__ == "__main__":
    for idx in range(int(sys.argv[2]), 64, int(sys.argv[3])):
        convert(Path(sys.argv[1]), idx)
