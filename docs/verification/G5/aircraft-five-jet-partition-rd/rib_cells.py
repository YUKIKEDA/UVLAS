"""Map rib cuts to the underlying skin chart."""

from itertools import pairwise

import cells
import numpy as np
from domain import HALF, gauss
from edge import invert
from geometry import HALF as OFFSET
from geometry import SCALE, B, K, normal
from scipy.optimize import brentq
from subcells import cuts


def pg_boundary(row, key, y):
    p, h = divmod(key, 4)
    v = y
    for _ in range(6):
        a = (p * (0.4 - v / 6) + h * (0.4 - 0.0125 * row) / 4) / 5
        n = normal(a, v)
        v = y + OFFSET * n[..., 1]
    return a + K * v - OFFSET * n[..., 0]


def aux_boundary(k, y):
    v = y
    for _ in range(6):
        cut = cells.transverse(v / 0.075, 0)[0][k]
        x = 0.1 + B * y - SCALE * cut
        v = invert(x, y)[2]
    return x


def options(m, x0, x1):
    # Keep only candidate curves crossing the longitudinal cell.
    ends = np.array([-1.0, 1.0])
    row = round(m.mid / 0.075)
    pool = []
    for r in (row - 1, row):
        for k in range(1, 20):

            def curve(w, r=r, k=k):
                return pg_boundary(r, k, m.mid + HALF * w)

            vals = curve(ends)
            if min(vals) < x1 and max(vals) > x0:
                pool.append((r, curve))
    for k in [1, 5]:

        def aux(w, k=k):
            return aux_boundary(k, m.mid + HALF * w)

        vals = aux(ends)
        if min(vals) < x1 and max(vals) > x0:
            pool.append((None, aux))
    return pool


def cell(m, x0, x1, n):
    def low(w):
        return np.maximum(x0, m.bounds(w)[0])

    def high(w):
        return np.minimum(x1, m.bounds(w)[1])

    def gap(x, w):
        return invert(x, m.mid + HALF * w)[2] - m.mid

    def zero(f):
        return lambda w: float(f(np.array([w]))[0])

    knots = [zero(lambda w, i=i, x=x: m.bounds(w)[i] - x) for x in (x0, x1) for i in (0, 1)]
    lines = options(m, x0, x1)
    for _, curve in lines:
        knots.extend(zero(lambda w, end=end, curve=curve: curve(w) - end(w)) for end in (low, high))
        knots.append(zero(lambda w, curve=curve: gap(curve(w), w)))
    for r, curve in lines:
        if r is not None:
            for j, aux in lines:
                if j is None:
                    knots.append(zero(lambda w, curve=curve, aux=aux: curve(w) - aux(w)))
    for end in (low, high):
        knots.append(zero(lambda w, end=end: gap(end(w), w)))
    if m.part < 2:
        knots.append(zero(lambda w: gap(m.bounds(w)[1 - m.part], w)))
    for lo, hi in pairwise(cuts(-1.0, 1.0, knots)):
        w, dw = gauss(lo, hi, n - 9)
        a, b = low(w), high(w)
        if np.all(a >= b):
            continue
        assert np.all(a < b)
        points = [a, b]
        for r, curve in lines:
            c = curve(w)
            mask = (c > a) & (c < b)
            if r is not None:
                mask &= (gap(c, w) >= 0) == (r == round(m.mid / 0.075))
            if np.any(mask):
                assert np.all(mask)
                points.append(c)
        span = gap(a, w) * gap(b, w) < 0
        if np.any(span):
            assert np.all(span)
            points.append(
                np.array(
                    [
                        brentq(lambda x, z=z: float(gap(np.array([x]), z)[0]), u, v, xtol=1e-15)
                        for u, v, z in zip(a, b, w, strict=True)
                    ]
                )
            )
        for u, v in pairwise(sorted(points, key=lambda x: x[0])):
            assert np.all(v > u)
            yield w, dw, u, v


def rib(m, k, n):
    for x0, x1 in pairwise(np.linspace(*m.knots[k : k + 2], 5)):
        yield from cell(m, x0, x1, n)
