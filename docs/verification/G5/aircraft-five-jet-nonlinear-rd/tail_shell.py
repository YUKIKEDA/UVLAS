"""Evaluate the tail laminate force and tangent."""

import horizontal
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from material import OUT, integrate
from pressure import LOAD, H


def run():
    with np.load(LOAD / "solution.npz") as src:
        u = src["q"][84051:][:, [4, 0]].reshape(-1, 6)
    coords, _ = horizontal.kernels(16)
    result = np.zeros((4962, 15))
    totals = np.zeros(2)
    smallest = np.inf
    count = 0
    for row in range(7):
        core, bound = spaces(tail.COMMON, "tail", row, 0)
        q = core @ u[tail.inside(row)] + bound @ u[:468]
        force = np.zeros((1595, 15))
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
                keys, t = src["keys"], src["q"]
            sl = slice(start, start + t.shape[1])
            start = sl.stop
            for cell in range(16):
                g, x, y, dx, dy, _ = coords(row, p, cell)
                phi = basis(keys, t, cell, x, y, du=dx, dv=dy, g=g)
                delta = (phi @ q[sl]).reshape(len(x), 9, 3, 2).transpose(0, 2, 1, 3)
                a, d = delta[..., 0], delta[..., 1]
                values, tally, det = integrate(g, (a, d, a + 1j * H * d), 0.0006)
                totals += tally
                smallest = min(smallest, det)
                count += len(x)
                force[sl] += phi.reshape(-1, t.shape[1]).T @ values.transpose(0, 2, 1, 3).reshape(
                    -1, 15
                )
        result[:468] += bound.T @ force
        result[tail.inside(row)] = core.T @ force
    np.savez(OUT / "tail.npz", load=result.reshape(-1, 5), total=totals, count=count, det=smallest)


if __name__ == "__main__":
    run()
