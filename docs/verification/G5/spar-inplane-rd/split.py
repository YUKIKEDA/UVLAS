"""Subdivide only the auxiliary basis, keeping the entire PG nullspace."""

from functools import lru_cache
from itertools import pairwise, product

import numpy as np
from geometry import initialize
from jets import pg, projected
from motion import prepare
from numpy.polynomial.legendre import Legendre, leggauss
from scipy.optimize import brentq
from span import functions
from variational import bound, transverse

COUNT = 1107


def limits(t, panel, i):
    low = projected(t, panel, (i + 1) / 4 if i < 3 else 1 - t / 32)
    high = projected(t, panel, i / 4)
    back, front = (bound(0.075 * t, side)[0] for side in (-1, 1))
    h = np.full_like(t, 0.002)
    return np.stack([low, (back - h) / 2, -h, 0 * h, h, (front + h) / 2, high])


@lru_cache
def strips(panel, i, j):
    interval = [j / 4, (j + 1) / 4]
    cuts = interval.copy()
    values = limits(np.array(interval), panel, i)
    for k, edge in product(range(1, 6), (0, 6)):
        left, right = values[k] - values[edge]
        if left * right < 0:

            def gap(t, k=k, edge=edge):
                v = limits(np.array([t]), panel, i)
                return v[k, 0] - v[edge, 0]

            cuts.append(brentq(gap, *interval))
    return tuple(pairwise(sorted(cuts)))


def grids(order):
    nodes, weights = leggauss(order)
    x, y = (a.ravel() for a in np.meshgrid(nodes, nodes, indexing="ij"))
    for panel, i, j in product(range(4), repeat=3):
        for start, end in strips(panel, i, j):
            t = start + (x + 1) * (end - start) / 2
            v = limits(t, panel, i)
            interior = (v[0] < v) & (v < v[-1])
            if np.any(interior != interior[:, :1]):
                raise ValueError("missed crossing")
            for a, b in pairwise([v[0], *v[interior[:, 0]], v[-1]]):
                width = a + (y + 1) * (b - a) / 2
                g = prepare(initialize(np.zeros(len(t), dtype=int), t, width))
                g.area = np.outer(weights, weights).ravel() * (b - a) * (end - start) / 4
                if np.min(g.area) <= 0:
                    raise ValueError("cell orientation")
                sign = np.where(abs(width) < 0.002, 0, np.sign(width))
                if sign.min() != sign.max():
                    raise ValueError("bond edge")
                yield (panel, i, j), int(sign[0]), g


def half(u, n):
    """Independent continuous modes added on the second half of an interval."""
    x = np.maximum(0, 2 * u - 1)
    for k in range(n):
        p = Legendre.basis(k)
        yield x * p(2 * x - 1), np.where(x > 0, 2 * p(2 * x - 1) + 4 * x * p.deriv()(2 * x - 1), 0)


def chord(g, side):
    data = np.zeros((len(g.t), 3, 98))
    a = 2 + 18 * int(side > 0)
    ids = np.r_[0:2, a : a + 18 * int(side != 0)]
    data[:, :, ids] = np.stack(transverse(g, side), axis=1)
    u = np.clip(g.w / 0.002, -1, 1)
    for k in range(6):
        p = Legendre.basis(k + 1)
        j = 38 + 2 * k
        data[:, 0, j : j + 2] = p(u)[:, None]
        if not side:
            data[:, 2, j : j + 2] = 500 * p.deriv()(u)[:, None]
    for k, (f, df) in enumerate(half((u + 1) / 2, 6)):
        j = 86 + 2 * k
        data[:, 0, j : j + 2] = f[:, None]
        if not side:
            data[:, 2, j : j + 2] = 250 * df[:, None]
    if side:
        edge, rate = bound(g.t * 0.075, side)
        span = edge - side * 0.002
        r = (g.w - side * 0.002) / span
        for k, (f, df) in enumerate(half(r, 6)):
            j = 50 + 18 * int(side > 0) + 3 * k
            data[:, :, j : j + 3] = np.column_stack([f, -r * rate * df / span, df / span])[
                :, :, None
            ]
    return data


def scalar(g, side, cell, table):
    degrees = np.r_[1, 2, np.tile([0, 1, 2], 12), np.tile([1, 2], 6)]
    powers = np.r_[degrees, degrees[2:]]
    v = chord(g, side)
    slots, values = pg(g, cell, table[cell])
    modes = [values]
    ids = [slots]
    index = 324
    for s, c in product((False, True), repeat=2):
        hats = list(half(g.t, 4)) if s else functions(g.t)[1:]
        span = np.arange(50, 98) if c else np.arange(50)
        for j, (h, dh) in enumerate(hats):
            keep = span[span != 1] if j == 3 and not s else span
            active = keep[np.any(v[:, :, keep] != 0, axis=(0, 1))]
            ids.append(index + np.searchsorted(keep, active))
            index += len(keep)
            block = h[:, None, None] * v[:, :, active]
            block[:, 1] += np.asarray(dh).reshape(-1, 1) * v[:, 0, active]
            modes.append(block[:, :, None, :] * np.eye(3)[powers[active]].T[None, None])
    if index != COUNT:
        raise ValueError(index)
    return np.concatenate(ids), np.concatenate(modes, axis=-1)


def fields(g, side, cell, table):
    ids, data = scalar(g, side, cell, table)
    return ids, np.concatenate([data[:, 1], data[:, 2], data[:, 0, 1:]], axis=1)
