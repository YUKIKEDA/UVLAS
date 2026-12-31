"""Evaluate the tail upper surface and its follower action."""

import horizontal
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from pressure import LOAD, OUT, H, tractions


def run():
    with np.load(LOAD / "solution.npz") as src:
        u = src["q"][84051:][:, [4, 0]].reshape(-1, 6)
    coords, _ = horizontal.kernels(16)
    result = np.zeros((4962, 18))
    totals = np.zeros((3, 6))
    for row in range(7):
        core, bound = spaces(tail.COMMON, "tail", row, 0)
        q = core @ u[tail.inside(row)] + bound @ u[:468]
        force = np.zeros((1595, 18))
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
                keys, t = src["keys"], src["q"]
            sl = slice(start, start + t.shape[1])
            start = sl.stop
            for cell in range(16):
                g, x, y, dx, dy, _ = coords(row, p, cell)
                phi = (
                    basis(keys, t, cell, x, y, du=dx, dv=dy, g=g)
                    .reshape(len(x), 3, 3, -1)
                    .sum(axis=2)
                )
                delta = (phi @ q[sl]).reshape(len(x), 3, 3, 2)
                base = np.stack([0 * g.pt, g.pt + 0.0006 * g.nt, g.pw + 0.0006 * g.nw], axis=1)
                pos = base + delta[:, :, :, 0]
                d = delta[:, :, :, 1]
                loads, _ = tractions(g, base, pos, d, pos + 1j * H * d)
                totals += loads.sum(axis=0)
                force[sl] += phi[:, 0].T @ loads.reshape(len(x), 18)
        result[:468] += bound.T @ force
        result[tail.inside(row)] = core.T @ force
    np.savez(OUT / "tail.npz", out=np.pad(result.reshape(-1, 6), ((0, 0), (0, 3))), total=totals)


if __name__ == "__main__":
    run()
