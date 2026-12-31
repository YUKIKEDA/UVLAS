"""Map the reference deformation from the skin and spar, then return nodal loads."""

import cells
import numpy as np
import upper
from domain import HALF
from edge import invert
from exterior import shapes
from geometry import SCALE, B, generators, initialize, tr
from motion import closed


def displacement(x, y, q, *, arm=False):
    _, a, v = invert(x, y)
    rows = (v / 0.075).astype(int)
    t = v / 0.075 - rows
    w = (0.1 + B * y - x) / SCALE
    c = 0.4 - v / 6
    p = (5 * a / c).astype(int)
    i = (4 * (5 * a - p * c) / (0.4 - rows * 0.0125)).astype(int)
    j = (4 * t).astype(int)
    col = np.sum(w >= cells.transverse(t, rows)[0], axis=0) - 1
    keys = np.column_stack([rows] if arm else [rows, p, i, j, col])
    values = np.zeros((len(x), 2 if arm else 3, 3))
    blocks = []
    for key in np.unique(keys, axis=0):
        idx = np.where(np.all(keys == key, axis=1))[0]
        r = key[0]
        g = initialize(rows[idx], t[idx], w[idx])
        g.station = np.arange(len(idx))
        if arm:
            base, _ = closed(g, np.zeros(3))
            g.arm = -tr(base[:, :3, :3])[:, :, 2]
            g.at = -g.arm @ generators(np.zeros(3), 1)[r, :3, :3].T
            ids = phi = None
        else:
            g.inv = np.linalg.inv(np.stack([g.pt[:, :2], g.pw[:, :2]], axis=1))
            ids, phi = shapes(None, g, key)
            values[idx] = phi @ q[ids]
        dofs = slice(6 * max(0, r - 1), 6 * (r + 1))
        u = q.ravel()[dofs]
        _, dx, _ = upper.analytic(g, arm)
        dx = dx[-len(u) :]
        values[idx] += np.einsum("j,jnik->nik", u, dx)
        blocks.append((idx, ids, phi, dofs, dx))

    def back(force, out):
        for idx, ids, phi, dofs, dx in blocks:
            load = force[idx]
            if ids is not None:
                out[ids] += (phi.reshape(-1, len(ids)).T @ load.reshape(-1, 6)).reshape(-1, 3, 2)
            out.reshape(-1, 2)[dofs] += dx.reshape(len(dx), -1) @ load.reshape(-1, 2)

    return values, back


def arm_value(m, xyz, section):
    def evaluate(u):
        x, y, z = u.T
        depth = invert(x, y)[0][:, 2] - z
        if m.part == 1:
            left, right = m.bounds((y - m.mid) / HALF)
            depth = depth * (right - x) / (right - left)
        return depth[:, None] * (section[:, 0] + (y - xyz[:, 1])[:, None] * section[:, 1])

    return np.stack([evaluate(xyz + 1e-20j * axis).imag / 1e-20 for axis in np.eye(3)], axis=1)
