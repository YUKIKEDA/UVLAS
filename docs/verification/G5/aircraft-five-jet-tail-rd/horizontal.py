"""Integrate the layered horizontal tail stiffness at each prescribed order."""

import inspect
import os
import sys
from pathlib import Path

import aft
import jets
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from numpy.polynomial.legendre import leggauss


def kernels(n):
    # Reuse the checked local formulas with the tail's physical thickness.
    functions = [jets.depth, jets.compressed, jets.direct]
    source = "\n".join(inspect.getsource(f) for f in functions)
    for name, rep in [("0.001", "0.0006"), ("1000 +", "1 / 0.0006 +"), ("2000 *", "2 / 0.0006 *")]:
        assert name in source
        source = source.replace(name, rep)
    scope = dict(vars(jets))
    exec(source, scope)
    coord = inspect.getsource(aft.coordinates)
    assert coord.count(", 8)") == 2
    coord = coord.replace(", 8)", ", len(x))")
    axes = dict(vars(aft))
    exec(coord, axes)
    tail.X, tail.W = leggauss(n)
    return axes["coordinates"], scope["compressed" if n == 16 else "direct"]


def integrate(n):
    coords, apply = kernels(n)
    u = tail.states()[:, 3:]
    f = np.zeros_like(u)
    work = 0.0
    points = 0
    for i in range(7):
        core, bound = spaces(tail.COMMON, "tail", i, 0)
        q = core @ u[tail.inside(i)] + bound @ u[:468]
        out = np.zeros_like(q)
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{5 * i + p}.npz") as src:
                local = src["keys"], src["q"]
            sl = slice(start, start + local[1].shape[1])
            start = sl.stop
            for cell in range(16):
                g, x, y, dx, dy, _ = coords(i, p, cell)
                g.t = x
                phi = basis(*local, cell, x, y, du=dx, dv=dy, g=g)[:, [3, 4, 5, 6, 7, 8, 1, 2]]
                field = phi @ q[sl]
                k = np.concatenate([apply(chunk) for chunk in jets.chunks(g)])
                action = (k @ field.reshape(-1, 24, 1)).reshape(-1, 8, 3)
                work += np.sum(action * field)
                out[sl] += phi.reshape(-1, len(q[sl])).T @ action.reshape(-1, 3)
                points += len(x)
        assert start == 1595
        f[:468] += bound.T @ out
        f[tail.inside(i)] = core.T @ out
    assert points == 35 * 16 * n * n
    np.savez(
        Path(os.environ["JET_TAIL"]) / f"tail{n}.npz",
        points=points,
        work=work,
        load=f.ravel(),
        u=u.ravel(),
    )


if __name__ == "__main__":
    integrate(int(sys.argv[1]))
