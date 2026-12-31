"""Use consistent geometry and integrate the Gramian and loads in one pass."""

import sys
from unittest.mock import patch

import batch
import numpy as np
from batch import OUT, REAL, aux, cells, coupled, join, mainwing, pg, points, select, strip
from direct_mass import rebuild
from sample import weights


def integrate(row, n, data, q, nodes, *, gram):
    f = np.zeros_like(nodes)
    load = np.zeros_like(q)
    start = 0
    assert not gram
    work = np.zeros((q.shape[1], q.shape[1]), dtype=REAL)
    for p in range(5):
        size = join.local(row, p)[1].shape[1]
        block = slice(start, start + size)
        for i, j, g, weight, shape in points(row, p, n, data):
            rebuild(row, g, j)
            mass, poly = weights(g, n) if hasattr(g, "area") else (weight, shape)
            ids, active, basis = aux(g)
            a = basis @ np.where(active[:, :, None], nodes[ids], 0).reshape(35, -1)
            val, scale, coef = pg(row, g, p, i, j)
            coeff = coef @ q[block]
            terms = coeff[:, None, :] * scale[:, :, None]
            field = (a + val @ terms.reshape(len(terms), -1)).reshape(len(a), 3, -1)
            moment = (poly.T[None] * mass[:, None, :]) @ poly
            back = moment @ field
            work += field.reshape(-1, q.shape[1]).T @ back.reshape(-1, q.shape[1])
            rhs = back.reshape(len(a), -1)
            f[ids[active]] += (basis.T @ rhs).reshape(35, 3, -1)[active]
            grad = (val.T @ rhs).reshape(len(terms), 3, -1)
            load[block] += coef.T @ np.sum(scale[:, :, None] * grad, axis=1)
        start += size
    assert start == 1595
    with np.load(OUT / f"inside{row}.npz") as src:
        np.savez(OUT / f"inner{n}-{row}.npz", work=work, cols=src["cols"])
        if n == 16:
            np.savez(OUT / f"inner{row}.npz", work=work, cols=src["cols"])
    return np.diag(work), load, f


if __name__ == "__main__":
    n = int(sys.argv[1])
    select(n)
    with (
        patch.object(cells, "projected", coupled.projected),
        patch.object(batch, "integrate", integrate),
    ):
        data = mainwing.contact()
        for row in range(int(sys.argv[3]), 16, 4):
            strip(row, n, data)
