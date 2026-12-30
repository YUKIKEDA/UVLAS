"""Nodal auxiliary basis, sparse gather and the PG embedding."""

from functools import lru_cache
from itertools import product

import numpy as np
from geometry import initialize
from numpy.polynomial.legendre import leggauss
from scipy.sparse import coo_matrix
from variational import bound

ORDER = 12
SKIN = np.full((129, 37, 3), -1)
active = np.ones_like(SKIN, dtype=bool)
active[0] = False
active[:, 12:25, 0] = False
SKIN[active] = np.arange(32, 12576)
MISSING = SKIN[8::8, 18, 2]
PATCHES = list(product(range(32), range(6)))


def blocks(row, col):
    beam = np.arange((row // 2 - 1) * 2, (row // 2 + 1) * 2)
    skin = SKIN[4 * row : 4 * row + 5, 6 * col : 6 * col + 7].ravel()
    return np.r_[beam[beam >= 0], skin[skin >= 0]]


def structure():
    pairs = []
    for patch in PATCHES:
        ids = blocks(*patch)
        pairs.append((ids[:, None] * 12576 + ids).ravel())
    keys = np.unique(np.concatenate(pairs))
    row = keys // 12576
    ptr = np.r_[0, np.cumsum(np.bincount(row))]
    return keys, (keys % 12576).astype("int32"), ptr.astype("int32")


def directions():
    a = np.cos(np.arange(1, 37729)).reshape(-1, 3)
    ids = np.arange(len(a))
    p = np.isin(ids, MISSING)
    z = (ids >= 32) & ~p
    initial = 0.0002 * np.sin(np.arange(1, 37729)).reshape(-1, 3)
    state = initial * (z | p)[:, None]
    values = np.stack([a * (ids < 32)[:, None], a * p[:, None], a * z[:, None], state], axis=-1)
    # Physical P columns replace only the missing nodal quadratic coefficients.
    rows = list(ids[~p])
    cols = rows.copy()
    factors = [1.0] * len(rows)
    for i, index in enumerate(MISSING):
        for j in range(8 * i + 1, min(129, 8 * i + 16)):
            coeff = 1 - abs(j - 8 * i - 8) / 8
            for power, sign in [(1, -1), (2, 1)]:
                rows.extend(SKIN[j, :, power])
                cols.extend([index] * 37)
                factors.extend([sign * coeff] * 37)
    transform = coo_matrix((factors, (rows, cols)), shape=(len(a), len(a))).tocsr()
    if not np.array_equal(transform.diagonal(), np.ones(len(a))):
        raise ValueError("PG embedding")
    return (transform @ values.reshape(len(a), 12)).reshape(-1, 4), transform.nnz


@lru_cache
def basis(p, x):
    nodes = np.arange(p + 1) / p
    values = []
    for i, r in enumerate(nodes):
        poly = np.polynomial.Polynomial.fromroots(np.delete(nodes, i))
        poly /= poly(r)
        values.append((poly(np.array(x)), poly.deriv()(np.array(x))))
    return np.stack(values, axis=-1)


def grid(row, col):
    x, wt = leggauss(ORDER)
    x = (1 + x) / 2
    u, v = (a.ravel() for a in np.meshgrid(x, x, indexing="ij"))
    t = (row % 2 + u) / 2
    y = 0.075 * (row // 2 + t)
    back, bd = bound(y, -1)
    front, fd = bound(y, 1)
    h = np.full_like(t, 0.002)
    limits = [back, -h, h, front]
    rates = [bd, h * 0, h * 0, fd]
    j = col // 2
    r = (col % 2 + v) / 2
    width = limits[j + 1] - limits[j]
    w = limits[j] + width * r
    speed = rates[j] + r * (rates[j + 1] - rates[j])
    g = initialize(np.full(len(t), row // 2), t, w)
    g.area = np.outer(wt, wt).ravel() * width / 16
    g.station = np.repeat(np.arange(ORDER) + ORDER * (row % 2), ORDER)
    a, b = basis(4, tuple(u))
    c, d = basis(6, tuple(v))
    val = a[:, :, None] * c[:, None, :]
    dw = a[:, :, None] * d[:, None, :] * (2 / width)[:, None, None]
    dt = 2 * b[:, :, None] * c[:, None, :] - speed[:, None, None] * dw
    shape = np.stack((val, dt, dw), axis=1)
    full = shape[:, :, None, :, :, None] * np.eye(3)[:, None, None, :]
    ids = SKIN[4 * row : 4 * row + 5, 6 * col : 6 * col + 7].ravel()
    g.shape = full.reshape(len(t), 9, -1)[:, :, ids >= 0] * 0.001
    g.ids = blocks(row, col)
    return g
