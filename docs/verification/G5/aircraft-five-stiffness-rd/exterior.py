"""Assemble span, chord and depth derivatives on the tapered main skin."""

import os
from pathlib import Path

import action
import cells
import numpy as np
from elastic import basis
from geometry import HALF, K
from join import Skin, local


def pg(g, row, p, i, j):
    y = 0.075 * (row + g.t)
    c = 0.4 - y / 6
    a = g.p[:, 0] + HALF * g.n[:, 0] - K * y
    fac = 8 / (0.4 - row * 0.0125)
    u = fac * (5 * a - p * c) - 2 * i - 1
    v = 8 * g.t - 2 * j - 1
    dt = fac * (5 * (g.pt[:, 0] + HALF * g.nt[:, 0] - 0.075 * K) + p * 0.0125)
    dw = fac * 5 * (g.pw[:, 0] + HALF * g.nw[:, 0])
    shape = basis(
        *local(row, p), 4 * i + j, u, v, du=(dt, dw), dv=(np.full_like(u, 8), np.zeros_like(u)), g=g
    )
    ids = 12576 + row * 1595 + max(0, p * 325 - 30) + np.arange(shape.shape[2])
    return ids, shape


def shapes(work, g, key):
    row, p, i, j, col = key
    cuts, speed = cells.transverse(g.t, row)
    g.span = cuts[col + 1] - cuts[col]
    g.v = (g.w - cuts[col]) / g.span
    g.speed = speed[col] + g.v * (speed[col + 1] - speed[col])
    g.u = 2 * g.t - j // 2
    g.sector = (2 * row + j // 2, col)
    z, a = cells.auxiliary(g)
    ids, b = pg(g, row, p, i, j)
    phi = np.concatenate([a, b], axis=2)[:, [0, 3, 6]]
    phi[:, 1:] = g.inv @ phi[:, 1:]
    return np.r_[z, ids], phi


def states():
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as data:
        lift = Skin(data)
        u = data["u"]
    q = np.zeros((12576 + 16 * 1595, 3, 2))
    q[:12576, :, 1] = lift.nodes
    q[12576:, :, 1] = np.vstack(lift.coeff)
    q[lift.free, :, 0] = action.states()[:37728, 3].reshape(-1, 3)[lift.free]

    def reduce(raw):
        cols = []
        for values in raw.T:
            lift.f[:] = values[:37728].reshape(-1, 3)
            lift.vol[:] = values[37728:].reshape(16, 1595, 3)
            cols.append(lift.reduce())
        return np.column_stack(cols)

    return u, q.reshape(-1, 2), reduce
