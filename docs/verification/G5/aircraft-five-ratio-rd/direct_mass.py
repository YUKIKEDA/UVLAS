"""Integrate positive self terms for the same frozen fields without a transpose."""

import sys
from unittest.mock import patch

import numpy as np
from batch import REAL, aux, cells, coupled, join, mainwing, pg, points, select
from freeze_pair import OUT
from geometry import face
from sample import weights


def rebuild(row, g, j):
    t = g.t.astype(REAL)
    w = g.w.astype(REAL)
    y = REAL(3) / 40 * (row + t)
    g.p, g.n, g.pt, g.pw, g.nt, g.nw = face(y, w)
    cuts, _ = cells.transverse(t, row)
    col = g.sector[1]
    g.v = (w - cuts[col]) / (cuts[col + 1] - cuts[col])
    g.u = 2 * t - j // 2


def mass(row, n, data, q, nodes):
    work = np.zeros((2, 2, 2), dtype=REAL)
    start = 0
    for p in range(5):
        size = join.local(row, p)[1].shape[1]
        block = slice(start, start + size)
        for i, j, g, weight, shape in points(row, p, n, data):
            dm, poly = weight, shape
            for mode in range(2):
                if mode:
                    rebuild(row, g, j)
                    if hasattr(g, "area"):
                        dm, poly = weights(g, n)
                ids, active, basis = aux(g)
                a = basis @ np.where(active[:, :, None], nodes[ids], 0).reshape(35, -1)
                val, scale, coef = pg(row, g, p, i, j)
                terms = (coef @ q[block])[:, None, :] * scale[:, :, None]
                field = (a + val @ terms.reshape(len(terms), -1)).reshape(len(a), 3, -1)
                work[mode, 0] += np.sum(dm[:, :, None] * (poly @ field) ** 2, axis=(0, 1))
                moment = (poly.T[None] * dm[:, None, :]) @ poly
                work[mode, 1] += np.sum(field * (moment @ field), axis=(0, 1))
        start += size
    assert start == 1595
    return work


if __name__ == "__main__":
    n = int(sys.argv[1])
    index = int(sys.argv[3])
    select(n)
    with patch.object(cells, "projected", coupled.projected), np.load(OUT / "fields.npz") as f:
        data = mainwing.contact()
        rows = [mass(i, n, data, f["coeff"][i], f["nodes"]) for i in range(index, 16, 2)]
        np.save(OUT / f"{n}-{index}.npy", np.stack(rows))
