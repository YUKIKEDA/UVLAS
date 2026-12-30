"""Rebuild original coefficient constraints from normalized volume columns."""

from functools import lru_cache
from math import comb
from pathlib import Path

import numpy as np
from first import projected
from scipy.sparse import coo_matrix


@lru_cache
def transform(x, dx, y, dy, degrees):
    a, b = degrees
    u = [comb(a, k) * x ** (a - k) * dx**k for k in range(a + 1 if dx else 1)]
    v = [comb(b, k) * y ** (b - k) * dy**k for k in range(b + 1 if dy else 1)]
    return np.convolve(u, v)


def entries(row, p, keys):
    # Edge numbers 0..2: chord seams; 3..6: span start; 7..10: span end.
    shrink = 1 / (32 - row)
    for key in map(int, keys):
        cell, term = divmod(key, 3072)
        s, t = divmod(cell, 4)
        field, code = divmod(term, 1024)
        a, b = divmod(code, 32)
        if (p, s) in ((0, 3), (1, 0)):
            bond = 3072 + 8192 * p + 2048 * t + 1024 * int(field == 1) + code
            yield key, bond, (0.25 if field == 2 else 1.0)
        edges = []
        if s == 0 and p:
            edges.append((p - 1, t, -1, 0, 0, 1, -1))
        if s == 3 and p < 3:
            edges.append((p, t, 1 - shrink * (2 * t + 1), -shrink, 0, 1, 1))
        if t == 0:
            if not row:
                edges.append((3 + p, s, 0, 1, -1, 0, -1))
            else:
                edges.append((3 + p, 2 * s, 0, 1, -1, 0, -1))
                if s:
                    edges.append((3 + p, 2 * s - 1, 0, 1, -1, 0, -1))
        if t == 3 and row < 15:
            edges.append((7 + p, 2 * s, -shrink * (2 * s + 1), 1 - shrink, 1, 0, 1))
            if s < 3:
                edges.append((7 + p, 2 * s + 1, 2 - shrink * (2 * s + 3), 1 - shrink, 1, 0, 1))
        for edge, piece, x, dx, y, dy, sign in edges:
            offset = 1024 * edge if edge < 3 else 20480 + 1024 * (edge - 3)
            for k, value in enumerate(transform(x, dx, y, dy, (a, b))):
                if value:
                    yield key, offset + 128 * piece + 32 * field + k, sign * value


def traces(work, row):
    blocks = []
    for p in range(4):
        with np.load(work / f"{4 * row + p}.npz") as f:
            keys, q = f["keys"], f["q"]
        nodes, r, coeff = zip(*entries(row, p, keys), strict=True)
        cols = np.searchsorted(keys, nodes)
        block = coo_matrix((coeff, (r, cols)), shape=(28672, len(keys))).tocsr()
        blocks.append((block, q))
    result = []
    for left, right in ((0, 20480), (20480, 24576), (24576, 28672)):
        live = np.unique(np.concatenate([x[left:right].nonzero()[0] for x, _ in blocks]))
        if left:
            # Preserve the original row numbering for both sides of each interface.
            live = np.array([i for i in range(4096) if (i % 1024) // 128 < 7 and i % 128 < 96])
        result.append(np.column_stack([x[live + left] @ q for x, q in blocks]))
    return result


def null(a, count):
    _, s, vt = np.linalg.svd(a, full_matrices=a.shape[0] < a.shape[1])
    rank = a.shape[1] - count
    return vt[rank:].T.copy(), vt[:rank].T.copy(), s[rank - 1], s[rank] if rank < len(s) else 0


def strip(work, row):
    a, b, t = traces(work, row)
    v, *s = projected(work, row)
    local = 324 if row == 15 else 246
    k, r, lower, h = null(np.vstack([b @ v, t @ v]), local)
    core = v @ k
    rest = v @ r
    err = max(np.max(abs(m @ core)) for m in [a, b, t])
    print(row, *s, lower, h, err, flush=True)
    np.savez(work / f"strip{row}.npz", core=core, rest=rest, b=b @ rest, t=t @ rest)


if __name__ == "__main__":
    import sys

    for row in range(int(sys.argv[2]), 16, int(sys.argv[3])):
        strip(Path(sys.argv[1]), row)
