"""Assemble the real skin strips, with verticals following their upper edge."""

import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import exterior
import join
import mesh
import numpy as np
import pullback
from assemble import spaces
from domain import quadrature
from edge import invert
from factor import depth, split, thin
from geometry import SCALE, B, initialize


def contact():
    entries = []
    for m in join.members():
        for i in range(m.count):
            grid = quadrature(m, i)
            xy, idx = np.unique(
                np.column_stack(m.horizontal(grid[3], grid[2])), axis=0, return_inverse=True
            )
            entries.append(np.column_stack([xy, np.bincount(idx, weights=grid[5])]))
    x, y, dm = np.vstack(entries).T
    _, a, v = invert(x, y)
    row = (v / 0.075).astype(int)
    t = v / 0.075 - row
    width = (0.1 + B * y - x) / SCALE
    c = 0.4 - v / 6
    p = (5 * a / c).astype(int)
    i = (4 * (5 * a - p * c) / (0.4 - row * 0.0125)).astype(int)
    j = (4 * t).astype(int)
    col = np.sum(width >= cells.transverse(t, row)[0], axis=0) - 1
    keys = np.column_stack([row, p, i, j, col])
    groups = {}
    for key in np.unique(keys, axis=0):
        ids = np.where(np.all(keys == key, axis=1))[0]
        groups.setdefault(tuple(key[:2]), []).append((key, ids))
    return groups, row, t, width, dm


def panel(data, row, p, ts):
    groups, allrows, t, width, dm = data
    pieces = []
    for i, j, g in cells.regions(row, p, ts):
        z, a = cells.auxiliary(g)
        _, b = exterior.pg(g, row, p, i, j)
        w = depth(pullback.material(g))
        pieces.append(
            (z, (w @ a[:, :3]).reshape(-1, len(z)), (w @ b[:, :3]).reshape(-1, b.shape[2]))
        )
    for key, idx in groups.get((row, p), []):
        g = initialize(allrows[idx], t[idx], width[idx])
        g.inv = np.broadcast_to(np.eye(2), (len(idx), 2, 2))
        ids, phi = exterior.shapes(None, g, key)
        n = sum(ids < 12576)
        ww = np.sqrt(dm[idx, None]) * phi[:, 0]
        pieces.append((ids[:n], ww[:, :n], ww[:, n:]))
    aux = np.unique(np.concatenate([z for z, _, _ in pieces]))
    k = pieces[0][2].shape[1]
    rows = sum(len(a) for _, a, _ in pieces)
    out = np.zeros((rows, k + len(aux)))
    start = 0
    for ids, a, b in pieces:
        block = slice(start, start + len(a))
        out[block, :k] = b
        out[block, k + np.searchsorted(aux, ids)] = a
        start = block.stop
    return aux, k, thin(out)


def row(data, free, fixed, velocity, i):
    ts = coupled.stations(i)
    entries = [panel(data, i, p, ts) for p in range(5)]
    aux = np.unique(np.concatenate([n for n, _, _ in entries]))
    keep = np.setdiff1d(aux, fixed)
    support = np.isin(keep, mesh.SKIN[8:128:8])
    private = keep[~support]
    boundary = keep[support]
    anchors = np.r_[private, boundary]
    loc = np.searchsorted(free, anchors)
    assert np.array_equal(free[loc], anchors)
    n = len(private)
    m = 456 if i else 0
    h = 1169
    if i:
        core, shared = spaces(join.COMMON, "coupled", i, 0)
        with np.load(join.WHOLE / "early/projection0.npz") as source:
            common = shared @ source["keep"][456:1210]
    else:
        first = np.load(join.RETAIN / "first0.npy")
        common = first[:1595]
    size = sum(len(r) for _, _, r in entries)
    result = np.zeros((size, m + len(anchors) + h))
    ids = np.r_[8009 + loc[:n], np.arange(m) + 1169 + (i - 1) * 456, 8009 + loc[n:], np.arange(h)]
    pos = start = 0
    for z, k, r in entries:
        block = slice(pos, pos + len(r))
        pg = slice(start, start + k)
        if i:
            result[block, n : n + m] = r[:, :k] @ core[pg]
        result[block, -h:] = r[:, :k] @ common[pg]
        for j, node in enumerate(z):
            if node in fixed:
                assert not i
                result[block, -h:] += (
                    r[:, k + j, None] * first[1595 + np.where(fixed == node)[0][0]]
                )
            else:
                target = np.where(anchors == node)[0][0]
                result[block, target + (m if target >= n else 0)] = r[:, k + j]
        pos = block.stop
        start = pg.stop
    assert start == 1595 and len(np.unique(ids)) == len(ids)
    record = split("main", i, result, ids, n + m)
    record["work"] = np.sum((result @ velocity[ids]) ** 2)
    return record


if __name__ == "__main__":
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as raw:
        free, fixed, velocity = raw["free"], raw["fixed"], raw["u"][96:].reshape(-1, 3)
    data = contact()
    with patch.object(cells, "projected", coupled.projected):
        for i in range(*map(int, sys.argv[1:])):
            print(json.dumps(row(data, free, fixed, velocity, i), allow_nan=False), flush=True)
