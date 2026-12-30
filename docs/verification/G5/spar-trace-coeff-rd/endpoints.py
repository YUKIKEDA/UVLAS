"""Lift native edge coefficients through the joint trace of a supported strip."""

from math import comb

import numpy as np
from first import projected
from scipy.linalg import block_diag


def native(work, row):
    blocks = []
    for p in range(4):
        with np.load(work / f"{4 * row + p}.npz") as d:
            keys, q = d["keys"], d["q"]
        matrix = np.zeros((2, 104, len(q[0])))
        for key, coeff in zip(keys, q, strict=True):
            cell, term = divmod(int(key), 3072)
            s, t = divmod(cell, 4)
            f, code = divmod(term, 1024)
            a, b = divmod(code, 32)
            if a > (10, 12, 1)[f]:
                raise ValueError("degree")
            if t not in (0, 3):
                continue
            shift = (13, 0, 24)[f]
            matrix[t // 3, s * 26 + shift + a] += (1 if t else (-1) ** b) * coeff
        blocks.append(matrix)
    return np.vstack([block_diag(*side) for side in zip(*blocks, strict=True)])


def inject(row, end):
    if end and row == 15:
        return np.eye(416)
    inv = (32 - row) / (4 * (32 - row - end))
    t = np.zeros((416, 104))
    for p in range(4):
        for s in range(4):
            shift = (2 * s + 1) * inv - 1
            for start, n in [(0, 13), (13, 11), (24, 2)]:
                for k in range(n):
                    for j in range(k + 1):
                        t[(4 * p + s) * 26 + start + j, p * 26 + start + k] = (
                            comb(k, j) * shift ** (k - j) * inv**j
                        )
    return t


def lift(row, reverse, v, b):
    H = b @ v
    if reverse:
        H = H[::-1]
    u, s, vt = np.linalg.svd(H, full_matrices=False)
    if reverse:
        u = u[::-1]
    core = v @ vt[373:].T
    right = v @ vt[:373].T
    target = u[:, :373].T @ block_diag(inject(row, 0), inject(row, 1))
    print(row, reverse, s[372], s[373], np.max(abs(b @ core)), flush=True)
    return {"core": core, "right": right, "target": target, "s": s[:373]}


if __name__ == "__main__":
    import sys
    from pathlib import Path

    source = Path(sys.argv[1])
    output = Path(sys.argv[2])
    for row in range(int(sys.argv[3]), 16, int(sys.argv[4])):
        v = projected(source, row)[0]
        b = native(source, row)
        for direction in (0, 1):
            np.savez(output / f"{row}-{direction}.lift.npz", **lift(row, direction, v, b))
