"""Intersect web cells with a fixed span interval and the nearby chord boundary."""

from itertools import pairwise

import cells
import numpy as np
from domain import HALF, HEIGHT, RADIUS, D, gauss, web_end
from edge import invert
from geometry import SCALE, B
from scipy.optimize import brentq


def cuts(a, b, functions):
    knots = [a, b]
    for fn in functions:
        if fn(a) * fn(b) < 0:
            x = brentq(fn, a, b, xtol=1e-15)
            if a + 1e-12 < x < b - 1e-12 and min(abs(x - y) for y in knots) > 1e-12:
                knots.append(x)
    return sorted(knots)


def web(m, k, n):
    for x0, x1 in pairwise(np.linspace(*m.knots[k : k + 2], 5)):
        first = max(0, int((x0 - 0.001) * 64 / 1.2))
        last = min(64, 1 + int((x1 + 0.001) * 64 / 1.2))
        for j in range(first, last):
            yield from web_cell(m, x0, x1, j, n)


def web_cell(m, x0, x1, j, n):
    def a(w):
        return web_end(j * 0.075 / 4, -RADIUS * np.atleast_1d(w))

    def b(w):
        return web_end((j + 1) * 0.075 / 4, -RADIUS * np.atleast_1d(w))

    def low(w):
        return np.maximum(x0, a(w))

    def high(w):
        return np.minimum(x1, b(w))

    def gap(x, w):
        _, u, v = invert(*m.horizontal(np.atleast_1d(x), np.atleast_1d(w)))
        return u - 0.6 * (0.4 - v / 6) - 0.05 * (0.4 - (j // 4) * 0.0125)

    lines = [lambda w, end=end, x=x: float(end(w)[0] - x) for end in (a, b) for x in (x0, x1)]
    for left, right in pairwise(cuts(-1.0, 1.0, lines)):
        mid = (left + right) / 2
        if low(mid)[0] >= high(mid)[0]:
            continue
        bounds = [lambda w, end=end: float(gap(end(w), w)[0]) for end in (low, high)]
        for s, t in pairwise(cuts(left, right, bounds)):
            w, dw = gauss(s, t, n - 9)
            lower, r = low(w), high(w)
            assert np.all(lower < r)
            crosses = gap(lower, w) * gap(r, w) < 0
            if not crosses.any():
                yield w, dw, lower, r
                continue
            assert crosses.all()
            q = np.array(
                [
                    brentq(lambda x, z=z: float(gap(x, z)[0]), x, y, xtol=1e-15)
                    for x, y, z in zip(lower, r, w, strict=True)
                ]
            )
            yield w, dw, lower, q
            yield w, dw, q, r


def validate(m, x, y):
    _, a, v = invert(x, y)
    row = (v / 0.075).astype(int)
    t = v / 0.075 - row
    c = 0.4 - v / 6
    p = (5 * a / c).astype(int)
    i = (4 * (5 * a - p * c) / (0.4 - row * 0.0125)).astype(int)
    w = (0.1 + B * y - x) / SCALE
    col = np.sum(w >= cells.transverse(t, row)[0], axis=0) - 1
    keys = [row, p, i, (4 * t).astype(int), col]
    if m.mid and m.part < 2:
        end = 0.1 + B * y + (2 * m.part - 1) * 0.002 * SCALE
        keys.append((invert(end, y)[2] / 0.075).astype(int))
    assert np.all(np.ptp(np.stack(keys), axis=1) == 0), (
        m,
        np.min(keys, axis=1),
        np.max(keys, axis=1),
    )


def volume(m, k, n, piece):
    widths, wt, lo, hi = piece
    long, dl = gauss(lo[:, None], hi[:, None], n)
    w = np.repeat(widths, n)
    long = long.ravel()
    validate(m, *m.horizontal(long, w))
    s, t = m.local(k, long, w, 0.0)
    assert min(s) > D / HEIGHT and max(s) < 1 and max(s) - D / HEIGHT < 0.25
    area = np.repeat(wt, n) * dl.ravel() * (HALF if m.mid else RADIUS)
    out = []
    for j in range(4):
        low = np.maximum(j / 4, s - D / HEIGHT)
        high = np.minimum((j + 1) / 4, s)
        z, dz = gauss(low[:, None], high[:, None], n)
        mass = 2700 * area[:, None] * HEIGHT * dz
        assert np.min(mass) > 0
        out.append(
            np.stack(
                [
                    z,
                    0 * z + t[:, None],
                    0 * z + w[:, None],
                    0 * z + long[:, None],
                    (s[:, None] - z) * HEIGHT,
                    mass,
                ]
            ).reshape(6, -1)
        )
    return np.concatenate(out, axis=1)
