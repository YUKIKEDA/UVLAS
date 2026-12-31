"""Evaluate one strip for all active weak directions before mass compression."""

import os
import sys
from itertools import pairwise
from pathlib import Path
from unittest.mock import patch

import numpy as np
from evaluate import (
    PG,
    REAL,
    aux,
    cells,
    coupled,
    join,
    mainwing,
    pg,
    points,
    select,
    spaces,
)

OUT = Path(os.environ["BATCH"])
POWER = Path(os.environ["POWER"])


def solve(r, b, *, transpose=False):
    x = b.copy()
    for i in range(len(x)) if transpose else reversed(range(len(x))):
        w = r[:i, i] @ x[:i] if transpose else r[i, i + 1 :] @ x[i + 1 :]
        x[i] = (b[i] - w) / r[i, i]
    return x


def prepare():
    sizes = [0]
    for i in range(16):
        with np.load(PG / f"main{i}.npz") as f:
            sizes.append(sizes[-1] + f["d"].shape[0])
    with np.load(PG / "main-coordinates.npz") as f, np.load(POWER / "selected16.npz") as source:
        ids = f["common"]
        u = source["basis"]
        v = u[-len(ids) :, -67:].astype(REAL)
        root = f["root"].astype(REAL)
        x = solve(root, v)
        np.savez(OUT / "common.npz", x=x, sizes=sizes, ids=ids)
        for i, (a, b) in enumerate(pairwise(sizes)):
            indices = np.flatnonzero(np.any(u[a:b], axis=0))
            np.savez(OUT / f"inside{i}.npz", cols=np.r_[indices, 235:302], base=u[a:b][:, indices])


def integrate(row, n, data, q, nodes, *, gram):
    f = np.zeros_like(nodes)
    load = np.zeros_like(q)
    start = 0
    work = np.zeros((q.shape[1], q.shape[1]) if gram else q.shape[1], dtype=REAL)
    for p in range(5):
        size = join.local(row, p)[1].shape[1]
        block = slice(start, start + size)
        for i, j, g, mass, poly in points(row, p, n, data):
            ids, active, basis = aux(g)
            a = basis @ np.where(active[:, :, None], nodes[ids], 0).reshape(35, -1)
            val, scale, coef = pg(row, g, p, i, j)
            coeff = coef @ q[block]
            terms = coeff[:, None, :] * scale[:, :, None]
            field = (a + val @ terms.reshape(len(terms), -1)).reshape(len(a), 3, -1)
            moment = (poly.T[None] * mass[:, None, :]) @ poly
            back = moment @ field
            if gram:
                work += field.reshape(-1, q.shape[1]).T @ back.reshape(-1, q.shape[1])
                continue
            work += np.sum(field * back, axis=(0, 1))
            rhs = back.reshape(len(a), -1)
            f[ids[active]] += (basis.T @ rhs).reshape(35, 3, -1)[active]
            grad = (val.T @ rhs).reshape(len(terms), 3, -1)
            load[block] += coef.T @ np.sum(scale[:, :, None] * grad, axis=1)
        start += size
    assert start == 1595
    return work, load, f


def strip(row, n, data, *, gram=False):
    with np.load(OUT / f"inside{row}.npz") as f, np.load(OUT / "common.npz") as common_data:
        cols = f["cols"]
        x = np.zeros((20509, len(cols)), dtype=REAL)
        common = common_data["ids"]
        x[common, -67:] = common_data["x"]
        base = f["base"]
    with np.load(PG / f"main{row}.npz") as src:
        ids, d, b = src["ids"], src["d"].astype(REAL), src["b"].astype(REAL)
    size = len(d)
    a, z = ids[:size], ids[size:]
    rhs = np.zeros((size, len(cols)), dtype=REAL)
    rhs[:, :-67] = base
    rhs[:, -67:] = -(b @ x[z, -67:])
    x[a] = solve(d, rhs)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as f:
        free, fixed = f["free"], f["fixed"]
    nodes = np.zeros((12576, len(cols)), dtype=REAL)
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
    work, load, f = integrate(row, n, data, q, nodes, gram=gram)
    if gram:
        np.savez(OUT / f"inner{row}.npz", work=work, cols=cols)
        return
    g = np.zeros_like(x)
    g[8009:] = f[free]
    if row:
        g[a[:456]] = core.T @ load
        g[:1169] = bands.T @ (shared.T @ load)
    else:
        g[:1169] = first.T @ np.r_[load, f[fixed]]
    private = solve(d, g[a], transpose=True)
    g[z] -= b.T @ private
    np.savez(OUT / f"q{n}-{row}.npz", private=private, shared=g[common], work=work, cols=cols)


if __name__ == "__main__":
    if sys.argv[1] == "prepare":
        prepare()
    else:
        order = int(sys.argv[1])
        select(order)
        with patch.object(cells, "projected", coupled.projected):
            vertical = mainwing.contact()
            strip(int(sys.argv[3]), order, vertical)
