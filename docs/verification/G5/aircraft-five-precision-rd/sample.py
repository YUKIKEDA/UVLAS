"""Evaluate the second strip before any QR compression of mass samples."""

import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import join
import mainwing
import mesh
import numpy as np
from assemble import spaces
from geometry import HALF, K, initialize
from numpy.polynomial.legendre import leggauss
from rule import select

PG = Path(os.environ["PGFIRST"])
OUT = Path(os.environ["PRECISE"])
REAL = np.longdouble if sys.argv[2].startswith("extended") else np.float64


def solve(r, b, *, transpose=False):
    x = b.copy()
    for i in range(len(x)) if transpose else reversed(range(len(x))):
        w = x[:i] @ r[:i, i] if transpose else r[i, i + 1 :] @ x[i + 1 :]
        x[i] = (b[i] - w) / r[i, i]
    return x


def recover():
    with np.load(PG / "main-coordinates.npz") as state:
        common = state["common"]
        x = np.zeros(20509, dtype=REAL)
        x[common] = solve(state["root"].astype(REAL), state["y"][common, 1].astype(REAL))
    with np.load(PG / "main1.npz") as f:
        ids, d, b = f["ids"], f["d"].astype(REAL), f["b"].astype(REAL)
        keep = ids[: len(d)]
        x[keep] = solve(d, -b @ x[ids[len(d) :]])
    core, shared = spaces(join.COMMON, "coupled", 1, 0)
    core = core.astype(REAL)
    with np.load(join.WHOLE / "early/projection0.npz") as f:
        coord = f["keep"][456:1210].astype(REAL) @ x[:1169]
    q = core @ x[1169:1625] + shared.astype(REAL) @ coord
    nodes = np.zeros(12576, dtype=REAL)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as f:
        free = f["free"]
    nodes[free] = x[8009:]
    assert np.array_equal(keep[:456], np.arange(1169, 1625))
    return d, q, nodes, core, free[keep[456:] - 8009]


def lagrange(x, n):
    if sys.argv[2].endswith("-stored"):
        nodes = np.arange(n + 1) / n
        values = []
        for i, r in enumerate(nodes):
            poly = np.polynomial.Polynomial.fromroots(np.delete(nodes, i))
            poly /= poly(r)
            values.append(np.polynomial.polynomial.polyval(x.astype(REAL), poly.coef.astype(REAL)))
        result = np.stack(values, axis=1)
        if REAL is np.float64:
            np.testing.assert_array_equal(result, mesh.basis(n, tuple(x))[0])
        return result
    v = x.astype(REAL) * n
    return np.stack(
        [
            np.prod([(v - j) / (i - j) for j in range(n + 1) if j != i], axis=0)
            for i in range(n + 1)
        ],
        axis=1,
    )


def aux(g):
    a = lagrange(g.u, 4)
    b = lagrange(g.v, 6)
    row, col = g.sector
    idx = mesh.SKIN[4 * row : 4 * row + 5, 6 * col : 6 * col + 7].reshape(-1, 3)
    present = (idx >= 0) & ~np.isin(idx, mesh.MISSING)
    value = (a[:, :, None] * b[:, None, :]).reshape(len(a), -1)
    return idx, present, value / 1000


def pg(g, p, i, j):
    keys, q = join.local(1, p)
    take = keys // 3072 == 4 * i + j
    terms = keys[take]
    t = g.t.astype(REAL)
    y = REAL(3) / 40 * (1 + t)
    c = REAL(2) / 5 - y / 6
    a = g.p[:, 0].astype(REAL) + REAL(HALF) * g.n[:, 0].astype(REAL) - REAL(K) * y
    u = 8 * (5 * a - p * c) / (REAL(31) / 80) - 2 * i - 1
    v = 8 * t - 2 * j - 1
    mode = terms // 1024 % 3
    val = u[:, None] ** (terms // 32 % 32) * v[:, None] ** (terms % 32)
    val[:, mode == 1] *= g.n[:, 2, None].astype(REAL) ** 3
    scale = np.array([[1, 0, 0], [-0.5, 1, 0], [0.25, -1, 1]], dtype=REAL)[mode]
    return val / 1000, scale, q[take].astype(REAL)


def weights(g, n):
    z, wt = leggauss(n - 9)
    h = ((np.arange(8, dtype=REAL)[:, None] + (1 + z.astype(REAL)) / 2) / 8).ravel()
    depth = h[None, :, None] / 1000
    t = g.pt[:, None].astype(REAL) + g.nt[:, None] * depth
    w = g.pw[:, None].astype(REAL) + g.nw[:, None] * depth
    det = (np.cross(t, w) * g.n[:, None]).sum(axis=2)
    mass = det * g.area[:, None] * np.tile(wt, 8) / 10
    assert mass.min() > 0
    return mass, np.column_stack([np.ones_like(h), h, h * h])


def points(p, n, data):
    for i, j, g in cells.regions(1, p, coupled.stations(1)):
        yield i, j, g, *weights(g, n)
    groups, rows, t, width, dm = data
    for key, index in groups.get((1, p), []):
        _, _, i, j, col = key
        g = initialize(rows[index], t[index], width[index])
        cuts, _ = cells.transverse(g.t, 1)
        g.v = (g.w - cuts[col]) / (cuts[col + 1] - cuts[col])
        g.u = 2 * g.t - j // 2
        g.sector = (2 + j // 2, col)
        yield i, j, g, dm[index, None].astype(REAL), np.array([[1, 0, 0]], dtype=REAL)


def evaluate(n):
    d, q, nodes, core, private = recover()
    data = mainwing.contact()
    load = np.zeros_like(q)
    f = np.zeros_like(nodes)
    work = np.zeros(3, dtype=REAL)
    start = 0
    for p in range(5):
        size = join.local(1, p)[1].shape[1]
        block = slice(start, start + size)
        for i, j, g, mass, poly in points(p, n, data):
            ids, active, basis = aux(g)
            a = basis @ np.where(active, nodes[ids], 0)
            val, scale, coef = pg(g, p, i, j)
            b = val @ ((coef @ q[block])[:, None] * scale)
            depth = (a + b) @ poly.T
            for k, x in enumerate((a @ poly.T, b @ poly.T, depth)):
                work[k] += np.sum(mass * x * x)
            back = (mass * depth) @ poly
            force = basis.T @ back
            f[ids[active]] += force[active]
            load[block] += coef.T @ np.sum(scale * (val.T @ back), axis=1)
        start += size
    assert start == 1595
    rhs = np.r_[core.T @ load, f[private]]
    action = solve(d, rhs, transpose=True)
    assert np.isfinite(action).all()
    np.save(OUT / f"{n}-{sys.argv[2]}.npy", action)
    return {
        "bits": np.finfo(REAL).nmant + 1,
        "work": work.astype(float).tolist(),
        "action": float(np.linalg.norm(action)),
    }


if __name__ == "__main__":
    order = int(sys.argv[1])
    select(order)
    with patch.object(cells, "projected", coupled.projected):
        print(json.dumps(evaluate(order), allow_nan=False, indent=2))
