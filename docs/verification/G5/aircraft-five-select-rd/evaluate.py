"""Reconstruct one shared projection on every strip and accumulate its transpose."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import numpy as np
from sample import (
    HALF,
    PG,
    REAL,
    K,
    aux,
    cells,
    coupled,
    initialize,
    join,
    mainwing,
    select,
    solve,
    spaces,
    weights,
)

OUTPUT = Path(os.environ["SELECTED"])


def pg(row, g, p, i, j):
    keys, q = join.local(row, p)
    take = keys // 3072 == 4 * i + j
    terms = keys[take]
    t = g.t.astype(REAL)
    y = REAL(3) / 40 * (row + t)
    c = REAL(2) / 5 - y / 6
    a = g.p[:, 0].astype(REAL) + REAL(HALF) * g.n[:, 0].astype(REAL) - REAL(K) * y
    u = 8 * (5 * a - p * c) / (REAL(32 - row) / 80) - 2 * i - 1
    v = 8 * t - 2 * j - 1
    mode = terms // 1024 % 3
    val = u[:, None] ** (terms // 32 % 32) * v[:, None] ** (terms % 32)
    val[:, mode == 1] *= g.n[:, 2, None].astype(REAL) ** 3
    scale = np.array([[1, 0, 0], [-0.5, 1, 0], [0.25, -1, 1]], dtype=REAL)[mode]
    return val / 1000, scale, q[take].astype(REAL)


def points(row, p, n, data):
    for i, j, g in cells.regions(row, p, coupled.stations(row)):
        yield i, j, g, *weights(g, n)
    groups, rows, t, width, dm = data
    for key, index in groups.get((row, p), []):
        _, _, i, j, col = key
        g = initialize(rows[index], t[index], width[index])
        cuts, _ = cells.transverse(g.t, row)
        g.v = (g.w - cuts[col]) / (cuts[col + 1] - cuts[col])
        g.u = 2 * g.t - j // 2
        g.sector = (2 * row + j // 2, col)
        yield i, j, g, dm[index, None].astype(REAL), np.array([[1, 0, 0]], dtype=REAL)


def integrate(row, n, data, q, nodes):
    f = np.zeros_like(nodes)
    load = np.zeros_like(q)
    start = 0
    work = REAL(0)
    for p in range(5):
        size = join.local(row, p)[1].shape[1]
        block = slice(start, start + size)
        for i, j, g, mass, poly in points(row, p, n, data):
            ids, active, basis = aux(g)
            a = basis @ np.where(active, nodes[ids], 0)
            val, scale, coef = pg(row, g, p, i, j)
            b = val @ ((coef @ q[block])[:, None] * scale)
            depth = (a + b) @ poly.T
            work += np.sum(mass * depth * depth)
            back = (mass * depth) @ poly
            f[ids[active]] += (basis.T @ back)[active]
            load[block] += coef.T @ np.sum(scale * (val.T @ back), axis=1)
        start += size
    assert start == 1595
    return work, load, f


def strip(row, n, phase, data):
    with np.load(PG / "main-coordinates.npz") as state:
        common = state["common"]
        direction = state["y"][common, 1].astype(REAL)
        direction /= np.linalg.norm(direction)
        x = np.zeros(20509, dtype=REAL)
        x[common] = solve(state["root"].astype(REAL), direction)
    with np.load(PG / f"main{row}.npz") as src:
        ids, d, b = src["ids"], src["d"].astype(REAL), src["b"].astype(REAL)
    size = len(d)
    a, z = ids[:size], ids[size:]
    x[a] = solve(d, -(b @ x[z]))
    if phase == "check":
        with np.load(OUTPUT / f"prepare16-{row}.npz") as raw:
            correction = raw["private"]
        x[a] -= solve(d, correction)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as f:
        free, fixed = f["free"], f["fixed"]
    nodes = np.zeros(12576, dtype=REAL)
    nodes[free] = x[8009:]
    if row:
        core, shared = spaces(join.COMMON, "coupled", row, 0)
        core, shared = core.astype(REAL), shared.astype(REAL)
        with np.load(join.WHOLE / "early/projection0.npz") as f:
            bands = f["keep"][456:1210].astype(REAL)
        q = core @ x[a[:456]] + shared @ (bands @ x[:1169])
    else:
        first = np.load(join.RETAIN / "first0.npy").astype(REAL)
        projected = first @ x[:1169]
        q = projected[:1595]
        nodes[fixed] = projected[1595:]
    work, load, f = integrate(row, n, data, q, nodes)
    g = np.zeros_like(x)
    g[8009:] = f[free]
    if row:
        g[a[:456]] = core.T @ load
        g[:1169] = bands.T @ (shared.T @ load)
    else:
        g[:1169] = first.T @ np.r_[load, f[fixed]]
    private = solve(d, g[a], transpose=True)
    g[z] -= b.T @ private
    transpose = correction @ private if phase == "check" else REAL(0)
    np.savez(
        OUTPUT / f"{phase}{n}-{row}.npz",
        private=private,
        shared=g[common],
        transpose=transpose,
        work=work,
    )


if __name__ == "__main__":
    order = int(sys.argv[1])
    select(order)
    with patch.object(cells, "projected", coupled.projected):
        vertical = mainwing.contact()
        for index in range(int(sys.argv[4]), int(sys.argv[4]) + 2):
            strip(index, order, sys.argv[3], vertical)
