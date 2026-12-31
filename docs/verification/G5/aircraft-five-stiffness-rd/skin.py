"""Compare the condensed elastic action to the energy of finite beam motions."""

import inspect
from unittest.mock import patch

import blend
import cells
import coupled
import mass
import numpy as np
import pullback
import reference
from elastic import finite, forces, save
from exterior import pg, states


def unweighted():
    body = inspect.getsource(blend.material_lines)
    assert body.count("generators(np.zeros(3), 1)[0]") == 1
    body = body.replace("generators(np.zeros(3), 1)[0]", "generators(np.zeros(3), 1)[g.row[0]]")
    scope = dict(vars(blend), independent=lambda g, m: (np.zeros((1, 1, 1)), np.zeros((1, 1, 3))))
    exec(body, scope)
    return scope["material_lines"]


def sample(g, q, ids, shape, *, pose, series):
    m = pullback.material(g)
    row = g.row[0]
    beam = slice(max(0, (row - 1) * 6), (row + 1) * 6)
    inc = q[beam, 1]
    x, dx, d2 = (pullback.linearize if row else blend.modified)(g, series)
    dx = dx[-len(inc) :]
    mode = (shape @ q.reshape(-1, 6)[ids]).reshape(len(g.t), 9, 3, 2).transpose(0, 2, 1, 3)
    delta = np.einsum("knij,k->nij", dx, inc)
    loads, det = forces(g, m, x + mode[..., 0], delta + mode[..., 1])
    response = dx.reshape(len(inc), -1) @ loads.reshape(-1, 2)
    response[:, 1] += pullback.polar(d2, loads[..., 0])[-len(inc) :, -len(inc) :] @ inc
    forces_local = shape.reshape(-1, len(ids)).T @ loads.transpose(0, 2, 1, 3).reshape(-1, 6)
    lines = (LINES if row else blend.material_lines)(g, m)

    def displaced(k):
        shift = mode[..., 0] + (0.0005 * k) * mode[..., 1]
        _, frame = lines(tuple(x[row] for x in pose[k]))
        return frame + shift[:, None] @ m.grad

    return beam, response, forces_local, finite(m, displaced), det


LINES = unweighted()


def run():
    u, q, reduce = states()
    f = np.zeros_like(q)
    expected = np.zeros(2)
    chain = mass.frames(1)
    left, log = pullback.element.interpolate(chain)
    minimum = np.inf
    for row in range(16):
        ts = coupled.stations(row)
        paths = reference.paths(chain, q[:, 1:], ts)
        twist = log[:, :, row : row + 1]
        pose = pullback.element.pose(left[:, :, row : row + 1], twist, ts)
        series = tuple(
            np.broadcast_to(y, (*y.shape[:2], 16, *y.shape[3:]))
            for y in (pose, pullback.product(pose, twist[:, :, :, None]))
        )
        for p in range(5):
            for i, j, g in cells.regions(row, p, ts):
                z, a = cells.auxiliary(g)
                k, b = pg(g, row, p, i, j)
                ids = np.r_[z, k]
                shape = np.concatenate([a, b], axis=2)
                beam, r, w, e, d = sample(g, q, ids, shape, pose=paths, series=series)
                f[beam] += r
                f.reshape(-1, 6)[ids] += w
                expected += e
                minimum = min(minimum, d)
    return save("skin", u, reduce(f), expected, minimum)


if __name__ == "__main__":
    with patch.object(cells, "projected", coupled.projected):
        raise SystemExit(not run())
