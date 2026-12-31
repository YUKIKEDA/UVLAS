"""Integrate web boundary terms with fixed longitudinal stations."""

import os
import sys
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

import mixed
import numpy as np
import subcells
from domain import RADIUS, REAR, G, gauss, web_end
from edge import invert
from geometry import HALF, normal

OUT = Path(os.environ["JET_SPAN"])


def station(v, w):
    return web_end(v, -RADIUS * np.atleast_1d(w))


def seam(v, width):
    a = 0.6 * (0.4 - v / 6) + 0.05 * width
    n = normal(a, v)
    return -(a - 0.65 * (0.4 - v / 6) - HALF * (n[..., 0] - REAR * n[..., 1])) / RADIUS


def transverse(q, v):
    w = np.zeros_like(q)
    for _ in range(6):
        w += (station(v, w) - q) * G / (REAR * RADIUS)
    return w


def cell(m, a, b, j, n):
    v0 = j * 0.075 / 4
    v1 = (j + 1) * 0.075 / 4
    width = 0.4 - (j // 4) * 0.0125
    low = max(a, float(station(v0, 1.0)[0]))
    high = min(b, float(station(v1, -1.0)[0]))
    if high <= low:
        return

    def gap(q, w):
        v = invert(*m.horizontal(np.atleast_1d(q), np.atleast_1d(w)))[2]
        return w - seam(v, width)

    knots = subcells.cuts(low, high, [lambda x, w=w: float(gap(x, w)[0]) for w in (-1.0, 1.0)])
    for v, edge in [(v0, -1.0), (v1, 1.0)]:
        for w in [edge, seam(v, width)]:
            s = float(station(v, w)[0])
            if -1 <= w <= 1 and low < s < high:
                knots.append(s)
    for lbound, upper in pairwise(sorted(set(knots))):
        q, dq = gauss(lbound, upper, n)
        left = -np.ones_like(q)
        right = np.ones_like(q)
        if q[0] < station(v0, -1.0)[0]:
            left = transverse(q, v0)
        if q[0] > station(v1, 1.0)[0]:
            right = transverse(q, v1)
        assert np.all((left >= -1) & (left < right) & (right <= 1))
        boundaries = [left, right]
        crosses = gap(q, left) * gap(q, right) < 0
        if crosses.any():
            assert crosses.all()
            root = np.zeros_like(q)
            for _ in range(7):
                root -= gap(q, root)
            assert np.all((left < root) & (root < right))
            boundaries.insert(1, root)
        for s, t in pairwise(boundaries):
            w, wt = gauss(s[:, None], t[:, None], n - 9)
            x = np.repeat(q, n - 9)
            subcells.validate(m, *m.horizontal(x, w.ravel()))
            yield np.stack([x, w.ravel(), (wt * dq[:, None] * RADIUS).ravel()])


def pieces(m, i, n):
    for a, b in pairwise(np.linspace(*m.knots[i : i + 2], 5)):
        first = max(0, int((a - 0.001) * 64 / 1.2))
        last = min(64, 1 + int((b + 0.001) * 64 / 1.2))
        for j in range(first, last):
            yield from cell(m, a, b, j, n)


if __name__ == "__main__":
    with patch.object(mixed, "pieces", pieces), patch.object(mixed, "OUT", OUT):
        mixed.run(int(sys.argv[1]), False)
