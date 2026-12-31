"""Recover the tangent of the relative transform using a complex increment."""

import mpmath as mp
import numpy as np
from scipy.spatial.transform import Rotation


def frame(node, vector):
    out = mp.matrix([[mp.mpf(str(x)) for x in row] for row in node])
    if vector:
        x, y, z = (mp.mpf(str(a)) for a in Rotation.from_matrix(node[:3, :3]).as_rotvec())
        out[:3, :3] = mp.expm(mp.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]]))
    return out


def gradient(left, right, *, vector):
    pair = [frame(node, vector) for node in (left, right)]
    h = mp.mpf("1e-25")
    result = []
    asym = 0
    for q in range(12):
        nodes = [x.copy() for x in pair]
        k, i = divmod(q, 6)
        if i < 3:
            nodes[k][i, 3] += 1j * h * mp.mpf("0.075")
        else:
            j = (i + 1) % 3
            r = (i + 2) % 3
            twist = mp.zeros(3)
            twist[j, r] = -1j * h
            twist[r, j] = 1j * h
            nodes[k][:3, :3] = nodes[k][:3, :3] * mp.expm(twist)
        a = nodes[0] ** -1 * nodes[1]
        cayley = (a - mp.eye(4)) * (a + mp.eye(4)) ** -1
        square = cayley * cayley
        term = cayley
        series = cayley.copy()
        for p in range(3, 24, 2):
            term = term * square
            series += term / p
        d = (2 * series).apply(lambda x: x.imag / h)
        rot = d[:3, :3]
        asym = max(asym, mp.norm(rot + rot.T))
        spin = (rot - rot.T) / 2
        result.append([*d[:3, 3], spin[2, 1], spin[0, 2], spin[1, 0]])
    return np.array(result, dtype=float).T, float(asym)


def precise(left, right, *, vector):
    with mp.workdps(50):
        return gradient(left, right, vector=vector)
