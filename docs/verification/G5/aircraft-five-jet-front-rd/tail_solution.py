"""Solve the independent tail block and sample three physical faces."""

import horizontal
import numpy as np
import recover
import tail
from assemble import spaces
from elastic import basis
from measure import TAIL

from structure import OUT


def sample(cols):
    coord, _ = horizontal.kernels(16)
    u = cols.reshape(-1, 9)
    sq = np.zeros((3, 3))
    count = 0
    for i in range(7):
        core, bound = spaces(tail.COMMON, "tail", i, 0)
        q = core @ u[tail.inside(i)] + bound @ u[:468]
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{5 * i + p}.npz") as src:
                keys, c = src["keys"], src["q"]
            sl = slice(start, start + c.shape[1])
            start = sl.stop
            for j in range(16):
                g, x, y, dx, dy, _ = coord(i, p, j)
                phi = basis(keys, c, j, x, y, du=dx, dv=dy, g=g)[:, :3]
                field = phi @ q[sl]
                for r, d in enumerate((0, 0.5, 1)):
                    val = field[:, 0] + d * (field[:, 1] + d * field[:, 2])
                    sq[r] += np.sum(val.reshape(-1, 3) ** 2, axis=0)
                count += len(x)
    assert count == 143360
    return np.sqrt(sq[:, 1:] / sq[:, :1])


def run():
    rhs = []
    for n in (16, 18):
        with np.load(TAIL / f"tail{n}.npz") as data:
            u = data["u"]
            rhs.append(data["load"])
    f = np.column_stack(rhs)
    x = recover.solve(*recover.factor(), f)
    obs = sample(np.column_stack([u, x - u[:, None]]))
    np.savez(OUT / "tail.npz", u=u, x=x, load=f, force=recover.action(x), field=obs)


if __name__ == "__main__":
    run()
