"""Cut rib cells with x as the outer coordinate and height order fixed."""

from collections import Counter
from itertools import pairwise

import mapped
import numpy as np
from domain import HALF, HEIGHT, RADIUS, REAR, G, gauss
from edge import invert
from interior import split
from scipy.optimize import brentq

STATS = Counter()


def roots(f, dx, a, b):
    knots = [a, b]
    if dx(a) > 0 > dx(b):
        knots.insert(1, brentq(dx, a, b, xtol=1e-15))
    result = []
    for lower, r in pairwise(knots):
        if f(lower) == 0:
            result.append(lower)
        if f(lower) * f(r) < 0:
            result.append(brentq(f, lower, r, xtol=1e-15))
    if len(result) > 1:
        STATS["double"] += 1
    return result


def patch(m, i, n, x_bounds, w_bounds):
    # F times the common chart height, in metres.
    r0, r1 = m.knots[i : i + 2]
    sign = 2 * m.part - 3
    shift = sign * REAR * RADIUS / G
    j = np.searchsorted(mapped.WEB.knots[1:-1], m.mid + shift)
    p0, p1 = mapped.WEB.knots[j : j + 2]
    sr = (m.center(r1) - m.center(r0)) / (r1 - r0)
    sw = (mapped.WEB.center(p1) - mapped.WEB.center(p0)) / (p1 - p0)

    def difference(x, y):
        x, y = np.atleast_1d(x), np.atleast_1d(y)
        x, y = np.broadcast_arrays(x, y)
        xr = 0.26 + REAR * y + sign * RADIUS
        a = invert(x, y)[0][:, 2] - m.center(r0) - sr * (x - r0)
        b = invert(xr, y)[0][:, 2] - mapped.WEB.center(p0) - sw * (y + shift - p0)
        return a - b

    def slope(x, y):
        x, y = np.broadcast_arrays(np.atleast_1d(x), np.atleast_1d(y))
        p, q = mapped.elevation(x, y).T
        a, b = mapped.elevation(0.26 + REAR * y + sign * RADIUS, y).T
        return p - sr, q - REAR * a - b + sw

    low, high = m.mid + HALF * np.array(w_bounds)
    side0, side1 = m.bounds(np.array(w_bounds))
    a, b = max(side0[0], x_bounds[0]), min(side1[1], x_bounds[1])
    if a >= b:
        return
    edges = [a, b, *(v for v in (side0[1], side1[0]) if a < v < b)]

    def line(x, c):
        return low + (x - c[0]) * (high - low) / (c[1] - c[0])

    for lo, hi in pairwise(sorted(set(edges))):
        mid = (lo + hi) / 2
        bottom = side1 if mid > side1[0] else None
        top = side0 if mid < side0[1] else None

        def floor(x, bottom=bottom):
            return low + 0 * x if bottom is None else line(x, bottom)

        def roof(x, top=top):
            return high + 0 * x if top is None else line(x, top)

        cuts = [lo, hi]
        for fn, side in ((floor, bottom), (roof, top)):

            def value(x, fn=fn):
                return float(difference(x, fn(x))[0])

            if side is None:
                cuts.extend(roots(value, lambda x, fn=fn: float(slope(x, fn(x))[0][0]), lo, hi))
            elif value(lo) * value(hi) < 0:
                cuts.append(brentq(value, lo, hi, xtol=1e-15))
        for u, v in pairwise(sorted(set(cuts))):
            assert v - u >= 1e-14
            x, dx = gauss(u, v, n)
            y0, y1 = floor(x), roof(x)
            assert np.all(y0 < y1)
            cross = difference(x, y0) * difference(x, y1) < 0
            limits = [y0, y1]
            if cross.any():
                assert cross.all()
                limits.insert(
                    1,
                    np.array(
                        [
                            brentq(lambda y, x=x: float(difference(x, y)[0]), lower, r, xtol=1e-15)
                            for x, lower, r in zip(x, y0, y1, strict=True)
                        ]
                    ),
                )
                STATS["cross"] += 1
            for left, right in pairwise(limits):
                y, dy = gauss(left[:, None], right[:, None], n - 9)
                area = dx[:, None] * dy
                loc = np.repeat(x, n - 9)
                depth = difference(loc, y.ravel())
                assert np.all(depth > 0) or np.all(depth < 0)
                assert abs(depth).max() < HEIGHT / 4
                tx, ty = slope(loc, y.ravel())
                assert min(ty) > 0 and min(ty + REAR * tx) > 0 and min(ty + mapped.B * tx) > 0
                STATS["pieces"] += 1
                yield np.stack([loc, (y.ravel() - m.mid) / HALF, area.ravel()])


def grid(m, i, n):
    for x in pairwise(np.linspace(*m.knots[i : i + 2], 5)):
        for w in pairwise([-1.0, split(m), 1.0]):
            yield from patch(m, i, n, x, w)
