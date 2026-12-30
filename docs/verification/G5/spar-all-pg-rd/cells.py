"""Quadrature over intersections of PG background cells and auxiliary supports."""

from functools import lru_cache
from itertools import pairwise, product

import mesh
import numpy as np
from geometry import HALF, SCALE, B, K, initialize, normal
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq
from variational import bound

N = 8
X, W = leggauss(N)
COUNTS = (295, 325, 325, 325)


def panel(stream, count):
    data = []
    while True:
        offset = stream.tell()
        line = stream.readline()
        if not line:
            break
        col, key, value = line.split()
        if int(col) == 0 and data and data[-1][0] > 0:
            stream.seek(offset)
            break
        data.append((int(col), int(key), float(value)))
    a = np.asarray(data)
    columns, key = a[:, :2].astype(int).T
    if len(np.unique(columns)) != count or columns.max() != count - 1:
        raise ValueError("missing PG columns")
    scales = np.zeros(count)
    np.maximum.at(scales, columns, np.abs(a[:, 2]))
    if np.any(scales != 1):
        raise ValueError("column normalization")
    table = {}
    for cell in range(16):
        mask = key // 3072 == cell
        terms, k = np.unique(key[mask] % 3072, return_inverse=True)
        ids, c = np.unique(columns[mask], return_inverse=True)
        coeff = np.zeros((len(terms), len(ids)))
        coeff[k, c] = a[mask, 2]
        table[cell] = ids, terms, coeff
    return table


def transverse(t, row):
    y = 0.075 * (row + t)
    h = np.full_like(t, 0.002)
    back, bd = bound(y, -1)
    front, fd = bound(y, 1)
    cuts = np.stack([back, (back - h) / 2, -h, 0 * h, h, (front + h) / 2, front])
    speed = np.stack([bd, bd / 2, 0 * h, 0 * h, 0 * h, fd / 2, fd])
    return cuts, speed


def projected(t, row, p, s):
    y = 0.075 * (row + t)
    c = 0.4 - y / 6
    a = p * c / 4 + s * (0.4 - row * 0.075 / 6) / 4
    n = normal(a, y)
    return (c / 4 - a + HALF * (n[:, 0] - B * n[:, 1])) / SCALE


def limits(t, row, p, i):
    cuts, _ = transverse(t, row)
    low = projected(t, row, p, (i + 1) / 4 if i < 3 else 1 - t / (32 - row))
    high = projected(t, row, p, i / 4)
    return np.stack([low, *cuts[1:6], high])


@lru_cache
def strips(row, p, i, j):
    interval = [j / 4, (j + 1) / 4]
    cuts = interval.copy()
    values = limits(np.array(interval), row, p, i)
    for k, edge in product(range(1, 6), (0, 6)):
        left, right = values[k] - values[edge]
        if left * right < 0:

            def gap(t, k=k, edge=edge):
                v = limits(np.array([t]), row, p, i)
                return v[k, 0] - v[edge, 0]

            cuts.append(brentq(gap, *interval))
    return tuple(pairwise(sorted(cuts)))


def times(a, b):
    return a + (1 + X) * (b - a) / 2


def timeline(row):
    time = set()
    for p, i, j in product(range(4), repeat=3):
        for a, b in strips(row, p, i, j):
            time.update(times(a, b))
    return np.array(sorted(time))


def regions(row, p, stations):
    for i, j in product(range(4), repeat=2):
        for start, end in strips(row, p, i, j):
            t = np.repeat(times(start, end), N)
            v = limits(t, row, p, i)
            inner = (v[0] < v) & (v < v[-1])
            if np.any(inner != inner[:, :1]):
                raise ValueError("crossing")
            cuts, speed = transverse(t, row)
            for a, b in pairwise([v[0], *v[inner[:, 0]], v[-1]]):
                width = a + np.tile((X + 1) / 2, N) * (b - a)
                col = int(np.searchsorted(cuts[:, 0], width[0]) - 1)
                span = cuts[col + 1] - cuts[col]
                s = (width - cuts[col]) / span
                if not np.all((s > 0) & (s < 1)):
                    raise ValueError("outside chord segment")
                g = initialize(np.full(len(t), row), t, width)
                g.area = np.outer(W, W).ravel() * (b - a) * (end - start) / 4
                g.station = np.searchsorted(stations, t)
                g.speed = speed[col] + s * (speed[col + 1] - speed[col])
                g.v = s
                g.span = span
                g.u = 2 * t - j // 2
                g.sector = (2 * row + j // 2, col)
                yield i, j, g


def auxiliary(g, *, embed_pg=False):
    a, b = mesh.basis(4, tuple(g.u))
    c, d = mesh.basis(6, tuple(g.v))
    val = a[:, :, None] * c[:, None, :]
    dw = a[:, :, None] * d[:, None, :] / g.span[:, None, None]
    dt = 2 * b[:, :, None] * c[:, None, :] - g.speed[:, None, None] * dw
    full = np.stack([val, dt, dw], axis=1)[:, :, None, :, :, None] * np.eye(3)[:, None, None, :]
    row, col = g.sector
    ids = mesh.SKIN[4 * row : 4 * row + 5, 6 * col : 6 * col + 7].ravel()
    active = ids >= 0
    if not embed_pg:
        active &= ~np.isin(ids, mesh.MISSING)
    return ids[active], full.reshape(len(g.t), 9, -1)[:, :, active] * 0.001


def pg(g, p, i, j, data):
    row = g.row[0]
    y = 0.075 * (row + g.t)
    scale = 32 / (0.4 - row * 0.075 / 6)
    u = scale * (g.p[:, 0] + HALF * g.n[:, 0] - K * y - p * (0.4 - y / 6) / 4) - 2 * i - 1
    v = 8 * g.t - 2 * j - 1
    if np.max(abs(u)) > 1 or np.max(abs(v)) > 1:
        raise ValueError("outside PG cell")
    ut = scale * (g.pt[:, 0] + HALF * g.nt[:, 0] - 0.075 * K + p * 0.075 / 24)
    uw = scale * (g.pw[:, 0] + HALF * g.nw[:, 0])
    ids, terms, coeff = data
    start = row * 1270 + sum(COUNTS[:p])
    result = np.zeros((len(u), 3, 3, len(ids)))
    for k in range(3):
        chosen = terms // 1024 == k
        a = (terms[chosen] // 32 % 32)[None, :]
        b = (terms[chosen] % 32)[None, :]
        z = u[:, None] ** a
        s = v[:, None] ** b
        c = coeff[chosen]
        value = (z * s) @ c
        dx = (a * u[:, None] ** np.maximum(a - 1, 0) * s) @ c
        dy = (b * v[:, None] ** np.maximum(b - 1, 0) * z) @ c
        mode = np.stack([value, ut[:, None] * dx + 8 * dy, uw[:, None] * dx], axis=1)
        if k == 1:
            nz = g.n[:, 2, None]
            mode[:, 1] += 3 * g.nt[:, 2, None] / nz * value
            mode[:, 2] += 3 * g.nw[:, 2, None] / nz * value
            mode *= nz[:, None] ** 3
        factor = np.array([[1, 0, 0], [-0.5, 1.0, 0], [0.25, -1, 1]])[k] / (
            75**k * (2 if k == 2 else 1)
        )
        result += mode[:, :, None] * factor[None, None, :, None]
    return ids + 12576 + start, result.reshape(len(u), 9, -1) * 0.001
