"""Polynomial decomposition and local-to-member indexing for a flat PG panel."""

import json
import sys
from functools import lru_cache
from itertools import product
from math import comb
from pathlib import Path

import numpy as np
from interface import cancel, read
from numpy.polynomial.legendre import leggauss, legvander


def family(field):
    if field == 2:
        return [(0, 0), (0, 1), (2, 1)]
    first, degree = (2, 9) if field == 0 else (1, 8)
    basic = [(0, 0), (0, 1), (0, 2), *((2, i) for i in range(first, 3))]
    return basic + [
        (k, i) for k in range(4) for i in range(first, degree + 1) if (k, i) not in basic
    ]


def indices(field):
    n = (4, 5, 3)[field]
    size = len(family(field))
    high = [(i, -1) for i in range(n, size)]
    edges = [(i, 0) for i in range(n)] + [(i, 1) for i in range(n)]
    internal = [*product(range(n), range(2, n)), *product(range(2), range(n, size))]
    return high, edges, internal


def exact():
    def pieces(mode):
        knot, degree = mode
        for cell in range(knot, 4):
            for i in range(degree + 1):
                yield cell, i, comb(degree, i) * (2 * (cell - knot) + 1) ** (degree - i)

    for f in range(3):
        raw = family(f)
        for group in indices(f):
            for i, j in group:
                yield {
                    (((4 * x + y) * 3 + f) * 19 + a) * 19 + b: u * v
                    for x, a, u in pieces(raw[i])
                    for y, b, v in pieces(raw[max(j, 0)])
                }


def rank(cols):
    bank = {}
    for item in cols:
        col = item
        while col:
            k = min(col)
            if k not in bank:
                bank[k] = col
                break
            col = cancel(col, bank[k], k)
    return len(bank)


def audit(path):
    old = read(path)
    new = list(exact())
    counts = [rank(cols) for cols in (old, new, new + old)]
    assert counts == [224] * 3
    return {"integer_ranks": counts, "volumes": [list(map(len, indices(f))) for f in range(3)]}


def pieces(field, x):

    degree = (9, 8, 1)[field]
    cell = np.clip((x.real * 4).astype(int), 0, 3)
    block = legvander(8 * x - 2 * cell - 1, degree) * np.sqrt(4 * (2 * np.arange(degree + 1) + 1))
    return (np.eye(4)[cell, :, None] * block[:, None, :]).reshape(len(x), -1)


@lru_cache
def normalization(field):
    n = (4, 5, 3)[field]
    nodes, w = leggauss(11)
    x = ((2 * np.arange(4)[:, None] + 1 + nodes) / 8).ravel()
    low = np.column_stack([np.maximum(0, x - k / 4) ** j for k, j in family(field)[:n]])
    fixed = pieces(field, x).T @ (low * np.tile(w / 8, 4)[:, None])
    if field == 2:
        return np.linalg.qr(fixed)[0]
    degree = (9, 8)[field]
    j = np.arange(degree + 1)
    scale = np.sqrt(4 * (2 * j + 1))
    rows = []
    for k in range(3):
        for d in range(2 - field):
            row = np.zeros((4, degree + 1))
            row[k] = scale * (j * (j + 1)) ** d
            row[k + 1] = -row[k] * (-1.0) ** (j + d)
            rows.append(row.ravel())
    q = np.linalg.qr(np.column_stack([fixed, np.array(rows).T]), mode="complete")[0]
    return np.column_stack((q[:, :n], q[:, n + len(rows) :]))


def values(field, x):
    return pieces(field, x) @ normalization(field)


def modes(s, t, w):
    groups = []
    for f in range(3):
        a = values(f, s)
        b = values(f, t)
        left, right = values(f, np.array([0.0, 1.0]))
        b -= (1 - t[:, None]) * left + t[:, None] * right
        b[:, 0], b[:, 1] = 1 - t, t
        for group in indices(f):
            groups.extend([w**f * a[:, i] * (b[:, j] if j >= 0 else 1) for i, j in group])
    return np.column_stack(groups)


def slots(count):
    base = 0
    ids = [[] for _ in range(count)]
    for f in range(3):
        high, edge, core = map(len, indices(f))
        width = edge // 2
        for i, idx in enumerate(ids):
            idx.extend(range(base, base + high))
            first = base + high + i * width
            idx.extend(range(first, first + edge))
            first = base + high + (count + 1) * width + i * core
            idx.extend(range(first, first + core))
        base += high + (count + 1) * width + count * core
    assert base == 154 * count + 70
    return np.array(ids)


if __name__ == "__main__":
    print(json.dumps(audit(Path(sys.argv[1])), indent=2))
