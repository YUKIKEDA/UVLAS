"""Differentiate the rigid-section extension at the reference placement."""

import blend
import numpy as np
import pullback
from geometry import NODES
from scipy.linalg import expm


class Beam:
    def __init__(self):
        self.left, self.twist = pullback.element.interpolate(NODES)

    def series(self, row, ts):
        a = self.left[:, :12, row : row + 1]
        b = self.twist[:, :12, row : row + 1]
        pose = pullback.element.pose(a, b, ts)
        return tuple(
            np.broadcast_to(x, (*x.shape[:2], 16, *x.shape[3:]))
            for x in (pose, pullback.product(pose, b[:, :, :, None]))
        )


def section(pair, t):
    # Logarithm via the Cayley transform, independent of the real power series.
    r = np.linalg.solve(pair[0], pair[1])
    a = np.linalg.solve(r + np.eye(4), r - np.eye(4))
    log = a.copy()
    term = a
    for i in range(3, 24, 2):
        term = term @ a @ a
        log += term / i
    return pair[0] @ expm((2 * t) * log)


def check(row, g, actual):
    k = len(g.t) // 2
    pair = NODES[row : row + 2]
    t = g.t[k]
    arm = np.linalg.solve(section(pair, t), np.r_[g.p[k], 1.0].astype(float))
    h = 1e-25
    expected = []
    for q in range(0 if row else 6, 12):
        ix, j = divmod(q, 6)
        moved = pair.astype(complex)
        if j < 3:
            moved[ix, j, 3] += 1j * h * 0.075
        else:
            v = np.eye(3)[j - 3]
            spin = np.cross(v, np.eye(3)).T
            moved[ix, :3, :3] = pair[ix, :3, :3] @ expm((1j * h) * spin)
        expected.append((section(moved, t) @ arm).imag[:3] / h)
    return float(np.linalg.norm(actual[:, k, :, 0] - expected) / np.linalg.norm(expected))


def columns(row, g, series):
    _, dx, _ = (pullback.linearize if row else blend.modified)(g, series)
    dx = dx[-(12 if row else 6) :]
    if g.sector[1] in (2, 3):
        assert np.max(abs(g.w)) < 0.002
        if row == 0:
            assert np.max(abs(blend.gradient(g)[0])) <= 1e-12
        error = check(row, g, dx)
    else:
        error = None
    return dx[:, :, :, [3, 4, 5, 6, 7, 8, 1, 2]].transpose(0, 1, 3, 2).reshape(
        len(dx), len(g.t), 24
    ), error
