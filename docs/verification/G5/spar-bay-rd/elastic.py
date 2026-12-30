"""Integrate anisotropic ply moments and pull back the full scalar jet basis."""

import numpy as np
from geometry import tr
from mechanics import LAW
from numpy.polynomial.legendre import leggauss
from variational import extend
from width import packed


def moments(g, nz):
    block = np.zeros((len(g.t), 26, 26))
    base, slope = extend(g)
    z, weights = leggauss(nz)
    for i, angle in enumerate(np.deg2rad([0, 45, -45, 90, 90, -45, 45, 0])):
        c, s = np.cos(angle), np.sin(angle)
        frame = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for node, weight in zip(z, weights, strict=True):
            d = (i + (1 + node) / 2) / 8
            depth = d * 0.001
            jac = np.stack([g.pt + g.nt * depth, g.pw + g.nw * depth, g.n], axis=-1)
            w = g.area * weight * 0.0000625 * np.linalg.det(jac)
            if np.min(w) <= 0:
                raise ValueError("orientation")
            pull = np.linalg.solve(jac, frame)
            op = np.zeros((8, 3))
            op[:3, 0] = op[3:6, 1] = [1, d, d * d]
            op[6:, 2] = [1000, 2000 * d]
            grad = op @ pull
            shape = packed(frame[:, None, :, :, None] * grad[:, :, None, None, :]).reshape(
                len(w), 24, 6
            )
            prescribed = np.concatenate([(base + depth * slope)[..., 1:], slope[..., :1]], axis=-1)
            load = packed(tr(frame)[:, None] @ prescribed @ pull[:, None])
            modes = np.concatenate([shape, load], axis=1)
            block += (modes @ LAW) @ tr(modes) * w[:, None, None]
    return block


def add(k, block, jet):
    n = jet.shape[-1]
    flat = jet.reshape(-1, n)
    for i in range(3):
        rows = slice(i, 3 * n, 3)
        for j in range(i + 1):
            cols = slice(j, 3 * n, 3)
            h = block[:, i:24:3, j:24:3]
            value = flat.T @ (h @ jet).reshape(-1, n)
            k[rows, cols] += value
            if i != j:
                k[cols, rows] += value.T
        value = flat.T @ block[:, i:24:3, 24:].reshape(-1, 2)
        k[rows, -2:] += value
        k[-2:, rows] += value.T
    k[-2:, -2:] += block[:, 24:, 24:].sum(axis=0)


def energy(block, jet, x):
    fields = (jet @ x.reshape(jet.shape[-1], 6)).reshape(len(jet), 24, 2)
    basis = np.concatenate([fields, np.broadcast_to(np.eye(2), (len(jet), 2, 2))], axis=1)
    return np.einsum("nij,nij->j", basis, block @ basis)
