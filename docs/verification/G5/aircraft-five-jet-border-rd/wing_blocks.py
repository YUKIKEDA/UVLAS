"""Build a symmetric border for each skin strip and its eccentric beam ends."""

import os
import sys
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import cells
import coupled
import jets
import join
import mesh
import numpy as np
import split
from attachment import Beam, columns
from jet_shape import aux, pg
from reuse import SELECT

OUT = Path(os.environ["JET_BORDER"])
DATA = Path(os.environ["ASSEMBLY"]) / "fields.npz"


def layout(row):
    with np.load(DATA) as data:
        free = data["free"]
        fixed = data["fixed"]
    nodes = np.intersect1d(mesh.SKIN[8 * row : 8 * row + 9], free)
    nodes = np.r_[fixed if not row else np.empty(0, int), nodes]
    inside = 456 * int(row > 0)
    start = 1169 + 456 * (row - 1)
    ids = np.r_[
        0:1169, start : start + inside, 8009 + np.searchsorted(free, nodes[(0 if row else 28) :])
    ]
    idx = np.r_[(96 + 3 * ids[:, None] + np.arange(3)).ravel(), max(row - 1, 0) * 6 : (row + 1) * 6]
    return nodes, idx


def mapping(row):
    if not row:
        return np.load(join.RETAIN / "first0.npy")
    core, bound = join.spaces(join.COMMON, "coupled", row, 0)
    with np.load(join.WHOLE / "early/projection0.npz") as src:
        shared = src["keep"][456:1210]
    return np.column_stack([bound @ shared, core])


def basis(cell, g, lookup):
    row, p, i, j = cell
    shape, q, scale, _ = pg(g, row, p, i, j)
    raw = (shape[:, :, None, :] * scale.T).transpose(1, 0, 2, 3).reshape(len(g.t), 9, -1)
    phi = raw[:, SELECT].astype(float) @ q.astype(float)
    card, ids, keep = aux(g, row)
    idx = lookup[ids[keep]]
    assert np.all(idx >= 0)
    nodal = np.zeros((len(g.t), 9, len(idx)))
    for k, (r, a) in enumerate(zip(*np.nonzero(keep), strict=True)):
        nodal[:, a::3, k] = card[:, :, r].T
    start = max(0, 325 * p - 30)
    return np.concatenate([phi, nodal[:, SELECT]], axis=2), np.r_[
        start : start + len(q.T), 1595 + idx
    ]


def accumulate(row, nodes):
    lookup = np.full(12576, -1)
    lookup[nodes] = np.arange(len(nodes))
    stations = coupled.stations(row)
    series = Beam().series(row, stations)
    regions = split.divided if row == 0 else cells.regions
    size = 1595 + len(nodes)
    width = 12 if row else 6
    blocks = {(i, j): np.zeros((size, size)) for i in range(3) for j in range(i, 3)}
    beam = np.zeros((size, 3, width))
    self_block = np.zeros((width, width))
    count = 0
    for p in range(5):
        for i, j, g in regions(row, p, stations):
            jets.rebuild(row, g, j)
            k = np.concatenate([jets.compressed(chunk) for chunk in jets.chunks(g)])
            b = columns(row, g, series)[0].transpose(1, 2, 0).astype(float)
            phi, idx = basis((row, p, i, j), g, lookup)
            load = k @ b
            self_block += b.reshape(-1, width).T @ load.reshape(-1, width)
            left = phi.reshape(-1, len(idx)).T
            grid = np.ix_(idx, idx)
            for a in range(3):
                beam[idx, a] += left @ load[:, a::3].reshape(-1, width)
                for c in range(a, 3):
                    other = k[:, a::3, c::3].copy() @ phi
                    blocks[a, c][grid] += left @ other.reshape(-1, len(idx))
            count += len(g.t)
    return blocks, beam, self_block, count


def project(k, t):
    m, n = t.shape
    d = n + len(k) - m
    out = np.empty((d, d))
    out[:n, :n] = (t.T @ k[:m, :m]) @ t
    out[:n, n:] = t.T @ k[:m, m:]
    out[n:, :n] = k[m:, :m] @ t
    out[n:, n:] = k[m:, m:]
    return out


def build(row):
    now = perf_counter()
    nodes, idx = layout(row)
    k, b, s, count = accumulate(row, nodes)
    t = mapping(row)
    size = len(idx) - len(s)
    m = len(t)
    a = np.lib.format.open_memmap(
        OUT / f"wing{row}.npy", mode="w+", dtype=float, shape=(len(idx), len(idx))
    )
    for i in range(3):
        for j in range(i, 3):
            z = project(k.pop((i, j)), t)
            if i == j:
                z = (z + z.T) * 0.5
            a[i:size:3, j:size:3] = z
            if i != j:
                a[j:size:3, i:size:3] = z.T
    z = np.vstack([t.T @ b[:m].reshape(m, -1), b[m:].reshape(len(b) - m, -1)]).reshape(size, len(s))
    a[:size, size:] = z
    a[size:, :size] = z.T
    a[size:, size:] = (s + s.T) / 2
    a.flush()
    with np.load(DATA) as data:
        u = data["u"]
    f = np.zeros_like(u)
    f[idx] = a @ u[idx]
    src = np.load(Path(os.environ["JET_BOND"]) / "split" / f"{row}-16.npz")["load"]
    print(
        row,
        len(idx),
        count,
        np.linalg.norm(f - src) / np.linalg.norm(src),
        perf_counter() - now,
        flush=True,
    )
    np.savez(OUT / f"strip{row}.npz", idx=idx, count=count, force=f)


if __name__ == "__main__":
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    with patch.object(cells, "projected", coupled.projected):
        for arg in sys.argv[3:]:
            build(int(arg))
