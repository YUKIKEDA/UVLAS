"""Combined scalar jets on the exact background cells split by the physical bond."""

from itertools import pairwise, product

import numpy as np
from geometry import HALF, SCALE, B, K, initialize, normal
from motion import prepare
from numpy.polynomial.legendre import leggauss
from span import functions
from variational import DEG, transverse

SIZE = 2 + 6 * DEG


def kernel(path):
    data = np.loadtxt(path)
    column, key = data[:, :2].astype(int).T
    n = column.max() + 1
    table = {}
    for panel, i, j in product(range(4), repeat=3):
        cell = (4 * panel + i) * 4 + j
        keep = key // 3072 == cell
        terms, index = np.unique(key[keep] % 3072, return_inverse=True)
        slots, loc = np.unique(column[keep], return_inverse=True)
        a = np.zeros((len(terms), len(slots)))
        a[index, loc] = data[keep, 2]
        table[panel, i, j] = (slots, terms, a)
    return int(n), table


def projected(t, panel, s):
    y = 0.075 * t
    c = 0.4 - y / 6
    a = panel * c / 4 + s * 0.1
    n = normal(a, y)
    return (c / 4 - a + HALF * (n[:, 0] - B * n[:, 1])) / SCALE


def grids(order):
    x, w = leggauss(order)
    t, d = np.meshgrid(x, x, indexing="ij")
    t, d = t.ravel(), d.ravel()
    for panel, i, j in product(range(4), repeat=3):
        station = (2 * j + 1 + t) / 8
        high = projected(station, panel, i / 4)
        low = projected(station, panel, (i + 1) / 4 if i < 3 else 1 - station / 32)
        splits = [low, high]
        if panel == 0 and i == 3:
            splits.insert(1, 0.002)
        if panel == 1 and i == 0:
            splits.insert(1, -0.002)
        for a, b in pairwise(splits):
            width = a + (b - a) * (d + 1) / 2
            g = prepare(initialize(np.zeros(len(t), dtype=int), station, width))
            g.area = np.outer(w, w).ravel() * (b - a) / 16
            if np.min(g.area) <= 0:
                raise ValueError("area")
            sign = np.where(abs(width) < 0.002, 0, np.sign(width))
            if sign.min() != sign.max():
                raise ValueError("boundary")
            yield (panel, i, j), int(sign[0]), g


def pg(g, cell, data):
    panel, i, j = cell
    y = 0.075 * g.t
    width = g.p[:, 0] + HALF * g.n[:, 0] - K * y - panel * (0.4 - y / 6) / 4
    u = 80 * width - 2 * i - 1
    v = 8 * g.t - 2 * j - 1
    ut = 80 * (g.pt[:, 0] + HALF * g.nt[:, 0] - 0.075 * K + panel * 0.075 / 24)
    uw = 80 * (g.pw[:, 0] + HALF * g.nw[:, 0])
    slots, terms, coeff = data
    result = np.zeros((len(u), 3, 3, len(slots)))
    for k in range(3):
        chosen = terms // 1024 == k
        a = (terms[chosen] // 32 % 32)[None, :]
        b = (terms[chosen] % 32)[None, :]
        z = u[:, None] ** a
        s = v[:, None] ** b
        m = coeff[chosen]
        val = (z * s) @ m
        dx = (a * u[:, None] ** np.maximum(a - 1, 0) * s) @ m
        dy = (b * v[:, None] ** np.maximum(b - 1, 0) * z) @ m
        modes = np.stack([val, ut[:, None] * dx + 8 * dy, uw[:, None] * dx], axis=1)
        if k == 1:
            nz = g.n[:, 2, None]
            modes[:, 1] += 3 * g.nt[:, 2, None] / nz * val
            modes[:, 2] += 3 * g.nw[:, 2, None] / nz * val
            modes *= nz[:, None] ** 3
        p = np.array([[1, 0, 0], [-0.5, 1.0, 0], [0.25, -1, 1]])[k] / (75**k * (2 if k == 2 else 1))
        result += modes[:, :, None, :] * p[None, None, :, None]
    return slots, result


def extra(g, side):
    f, dt, dw = transverse(g, side)
    powers = np.r_[1, 2, np.tile([0, 1, 2], DEG if side else 0)]
    start = 2 + (3 * DEG if side > 0 else 0)
    ix = np.r_[0:2, start : start + len(powers) - 2]
    blocks = []
    slots = []
    for j, (h, dh) in enumerate(functions(g.t[:, None])[1:]):
        vals = np.stack([h * f, h * dt + dh * f, h * dw], axis=1)
        blocks.append(vals[:, :, None, :] * np.eye(3)[powers].T[None, None])
        slots.extend(j * SIZE + ix)
    return np.asarray(slots), np.concatenate(blocks, axis=-1)


def joined(g, side, cell, table):
    a, x = extra(g, side)
    b, y = pg(g, cell, table[cell])
    slots = np.r_[a, b + 4 * SIZE]
    data = np.concatenate([x, y], axis=-1)
    return slots, np.concatenate([data[:, 1], data[:, 2], data[:, 0, 1:]], axis=1)
