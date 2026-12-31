"""Integrate weight, dead traction and inward pressure through the actual skin charts."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import blend
import cells
import coupled
import horizontal
import jets
import numpy as np
import pullback
import split
import tail
from assemble import spaces
from attachment import Beam
from elastic import basis
from jet_shape import R, aux, pg
from wing_blocks import layout, mapping

OUT = Path(os.environ["JET_GRAVITY"])
ACC = -9.80665
Z, W = jets.leggauss(3)
RULE = list(zip((1 + Z) / 2, W / 2, strict=True))


def forces(g, h):
    def area(d):
        return np.cross(g.pt + d * h * g.nt, g.pw + d * h * g.nw) * g.area[:, None]

    result = np.zeros((len(g.area), 3, 3, 4))
    top = area(1.0)
    bottom = area(0.0)
    assert np.all(top[:, 2] > 0)
    result[:, :, 2, 1] = 10 * np.linalg.norm(top, axis=1)[:, None]
    result[:, :, :, 2] = -10 * top[:, None]
    result[:, 0, 2, 3] = 10 * np.linalg.norm(bottom, axis=1)
    for d, w in RULE:
        mass = np.sum(area(d) * g.n, axis=1) * h * w * 1600
        result[:, :, 2, 0] += ACC * mass[:, None] * np.array([1, d, d * d])
    return result


def main(row, n):
    cells.N = n
    cells.X, cells.W = jets.leggauss(n)
    stations = coupled.stations(row)
    series = Beam().series(row, stations)
    regions = split.divided if row == 0 else cells.regions
    nodes, idx = layout(row)
    delta = np.zeros((12 if row else 6, 4), dtype=R)
    vol = np.zeros((1595, 3, 4), dtype=R)
    nodal = np.zeros((12576, 3, 4), dtype=R)
    total = np.zeros((3, 4), dtype=R)
    for p in range(5):
        for i, j, g in regions(row, p, stations):
            jets.rebuild(row, g, j)
            f = forces(g, 0.001)
            total += f[:, 0].sum(axis=0)
            shape, q, scale, _ = pg(g, row, p, i, j)
            card, ids, keep = aux(g, row)
            _, dx, _ = (pullback.linearize if row else blend.modified)(g, series)
            delta += dx[-len(delta) :, :, :, :3].transpose(0, 1, 3, 2).reshape(
                len(delta), -1
            ) @ f.reshape(-1, 4)
            pos = max(0, 325 * p - 30)
            raw = (shape[0].T @ f.reshape(len(f), -1)).reshape(len(q), 3, 12)
            vol[pos : pos + q.shape[1]] += (q.T @ np.sum(raw * scale[:, :, None], axis=1)).reshape(
                -1, 3, 4
            )
            field = (card[0].T @ f.reshape(len(f), -1)).reshape(-1, 3, 3, 4)
            np.add.at(nodal, ids[keep], field[keep])
    t = mapping(row)
    flat = np.concatenate([vol, nodal[nodes]]).reshape(-1, 12)
    load = np.vstack([(t.T @ flat[: len(t)]).reshape(-1, 4), flat[len(t) :].reshape(-1, 4), delta])
    np.savez(OUT / f"wing{row}-{n}.npz", idx=idx, load=load, total=total)


def aft(n):
    coords, _ = horizontal.kernels(n)
    load = np.zeros((4962, 12))
    total = np.zeros((3, 4))
    for i in range(7):
        vol = np.zeros((1595, 12))
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{5 * i + p}.npz") as src:
                keys, q = src["keys"], src["q"]
            sl = slice(start, start + q.shape[1])
            start = sl.stop
            for cell in range(16):
                g, x, y, dx, dy, _ = coords(i, p, cell)
                phi = basis(keys, q, cell, x, y, du=dx, dv=dy, g=g)[:, :3]
                f = forces(g, 0.0006)
                total += f[:, 0].sum(axis=0)
                vol[sl] += phi.reshape(-1, q.shape[1]).T @ f.reshape(-1, 12)
        core, bound = spaces(tail.COMMON, "tail", i, 0)
        load[:468] += bound.T @ vol
        load[tail.inside(i)] = core.T @ vol
    np.savez(OUT / f"tail{n}.npz", load=load.reshape(-1, 4), total=total)


if __name__ == "__main__":
    worker = int(sys.argv[3])
    for n in (16, 18):
        if worker == 3:
            aft(n)
        else:
            with patch.object(cells, "projected", coupled.projected):
                for row in range(worker, 16, 3):
                    main(row, n)
