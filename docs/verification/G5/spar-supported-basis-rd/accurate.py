"""Evaluate the first-stage contact and chord constraints in fixed point."""

import sys
from fractions import Fraction
from functools import lru_cache
from math import comb
from pathlib import Path

import numpy as np
import volume

BITS = 256
UNIT = 1 << BITS


@lru_cache
def jet(i, j, key):
    cell, term = divmod(key, 3072)
    s, t = divmod(cell, 4)
    field, code = divmod(term, 1024)
    a, b = divmod(code, 32)
    result = []
    if (j, s) in ((0, 3), (1, 0)):
        bond = 3072 + 8192 * j + 2048 * t + 1024 * int(field == 1) + code
        result.append((bond, UNIT // 4 if field == 2 else UNIT))
    if s == 0 and j:
        result.append(((j - 1) * 1024 + 128 * t + 32 * field + b, -((-1) ** a) * UNIT))
    if s == 3 and j < 3:
        slope = Fraction(-1, 32 - i)
        x = 1 + slope * (2 * t + 1)
        for k in range(a + 1):
            value = comb(a, k) * x ** (a - k) * slope**k
            result.append((j * 1024 + 128 * t + 32 * field + b + k, round(value * UNIT)))
    return result


def exact(work, idx):
    pivots = volume.extract(work / f"{idx}.vol", BITS, keep=True)
    i, j = divmod(idx, 4)
    with (work / f"{idx}.wide").open("w") as file:
        for col in pivots.values():
            projected = {}
            for k, y in col.items():
                for r, factor in jet(i, j, k):
                    projected[r] = projected.get(r, 0) + factor * y
            for r, v in projected.items():
                print(r, (v + UNIT // 2) >> BITS, end=" ", file=file)
            print(file=file)
    keys = np.array(sorted({r for col in pivots.values() for r in col}))
    slots = {k: i for i, k in enumerate(keys)}
    a = np.zeros((len(keys), len(pivots)))
    for n, col in enumerate(pivots.values()):
        for k, y in col.items():
            a[slots[k], n] = y / UNIT
    with np.load(work / f"{idx}.npz") as f:
        if not np.array_equal(f["keys"], keys):
            raise ValueError("keys")
        q = f["q"]
    transform = q.T @ a
    np.save(work / f"{idx}.map", transform)
    print(idx, np.linalg.norm(a - q @ transform) / np.linalg.norm(a), flush=True)


if __name__ == "__main__":
    for idx in range(int(sys.argv[2]), 64, int(sys.argv[3])):
        exact(Path(sys.argv[1]), idx)
