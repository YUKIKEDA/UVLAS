"""Resolve the strip's volume coordinates into internal and shared motions."""

import json
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from traces import transform


def entries(base, i, p, keys, *, exact=False):
    main = base == "coupled"
    shrink = 1 / (32 - i) if main else 3 / (70 - 3 * i)
    if exact:
        shrink = Fraction(1, 32 - i) if main else Fraction(3, 70 - 3 * i)
    for col, key in enumerate(map(int, keys)):
        cell, term = divmod(key, 3072)
        s, t = divmod(cell, 4)
        field, code = divmod(term, 1024)
        a, b = divmod(code, 32)
        if main and p == 1 and s <= 1:
            yield (
                col,
                4096 + 8192 * s + 2048 * t + 1024 * int(field == 1) + code,
                (1.0, -0.5, 0.25)[field],
            )
        edges = []
        if s == 0 and p:
            edges.append((p - 1, t, -1, 0, 0, 1, -1))
        if s == 3 and p < 4:
            edges.append((p, t, 1 - shrink * (2 * t + 1), -shrink, 0, 1, 1))
        if t == 0:
            if i == 0:
                edges.append((20 + p, s, 0, 1, -1, 0, -1))
            else:
                edges.append((20 + p, 2 * s, 0, 1, -1, 0, -1))
                if s:
                    edges.append((20 + p, 2 * s - 1, 0, 1, -1, 0, -1))
        if t == 3 and i < (15 if main else 6):
            edges.append((25 + p, 2 * s, -shrink * (2 * s + 1), 1 - shrink, 1, 0, 1))
            if s < 3:
                edges.append((25 + p, 2 * s + 1, 2 - shrink * (2 * s + 3), 1 - shrink, 1, 0, 1))
        for edge, piece, x, dx, y, dy, sign in edges:
            for k, c in enumerate(transform(x, dx, y, dy, (a, b))):
                if c:
                    yield col, 1024 * edge + 128 * piece + 32 * field + k, sign * c


def constraints(folder, base, i):
    blocks = []
    for p in range(5):
        with np.load(folder / f"{base}-{5 * i + p}.npz") as f:
            keys, q = f["keys"], f["q"]
        cols, rows, values = zip(*entries(base, i, p, keys), strict=True)
        blocks.append((coo_matrix((values, (rows, cols)), shape=(30720, len(keys))).tocsr(), q))
    parts = []
    for left, right in [(0, 20480), (20480, 30720)]:
        live = np.unique(np.concatenate([x[left:right].nonzero()[0] for x, _ in blocks]))
        parts.append(np.column_stack([x[live + left] @ q for x, q in blocks]))
    return parts


def split(m, r):
    _, s, v = np.linalg.svd(m, full_matrices=m.shape[0] < m.shape[1])
    return v[r:].T.copy(), v[:r].T.copy(), [s[r - 1], s[r] if r < len(s) else 0.0]


def basis(a, b, r, t):
    q, _, gap_a = split(a, r)
    k, m, gap_b = split(b @ q, t)
    inside = q @ k
    boundary = q @ m
    u = np.column_stack([inside, boundary])
    gram = np.max(abs(u.T @ u - np.eye(u.shape[1])))
    residual = max(np.max(abs(a @ u)), np.max(abs(b @ inside)))
    return (
        inside,
        boundary,
        {"residual": residual, "gram": gram, "internal_gap": gap_a, "seam_gap": gap_b},
    )


def angle(q, z):
    return np.linalg.norm(q - z @ (z.T @ q), ord=2)


def inspect(folder, base, i):
    index, r, _, _, t, count = map(
        int, (folder / f"{base}-rank.log").read_text().splitlines()[i].split()
    )
    assert index == i
    a, b = constraints(folder, base, i)
    inside, boundary, forward = basis(a, b, r, t)
    assert inside.shape == (1595, count)
    other, seam, reverse = basis(a[::-1], b[::-1], r, t)
    result = {
        "forward": forward,
        "reverse": reverse,
        "inside": angle(inside, other),
        "boundary": angle(boundary, seam),
    }
    print(i, result, flush=True)
    (folder / f"{base}-{i}.json").write_text(json.dumps(result, allow_nan=False) + "\n")


if __name__ == "__main__":
    folder, base, start, step = sys.argv[1:]
    for j in range(int(start), 16 if base == "coupled" else 7, int(step)):
        inspect(Path(folder), base, j)
