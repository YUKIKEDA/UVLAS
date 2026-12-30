"""Nodal perturbations, direct material line images and load-point positions."""

import nodes
import numpy as np
from element import DIRECTIONS
from geometry import F, generators, mv, tr
from mechanics import NORMAL
from scipy.spatial.transform import Rotation


def samples(chain, t, step):
    endpoints = chain[np.arange(16)[:, None] + [0, 1]]
    u = step * DIRECTIONS[:, None]
    p = endpoints[..., :3, 3] + u[..., :3]
    rot = endpoints[..., :3, :3] @ nodes.rotate(u[..., 3:])
    left, right = rot[:, :, 0], rot[:, :, 1]
    rel = tr(left) @ right
    w = Rotation.from_matrix(rel.reshape(-1, 3, 3)).as_rotvec().reshape(*rel.shape[:-1])
    dp = mv(tr(left), p[:, :, 1] - p[:, :, 0])
    v = np.linalg.solve(nodes.jacobian(w), dp[..., None])[..., 0]
    spin = w[:, :, None] * t[:, None]
    orientation = left[:, :, None] @ nodes.rotate(spin)
    pos = p[:, :, 0, None] + mv(left[:, :, None] @ nodes.jacobian(spin), t[:, None] * v[:, :, None])
    return v, w, pos, orientation


def power(x):
    return np.sum(x * x, axis=-1)


def direct(chain, t, material, face, step):
    v, w, pos, rot = samples(chain, t, step)
    arm, area = face
    point = pos[:, :, :, None] + mv(rot[:, :, :, None], arm[..., :3])
    work = np.einsum("detw,etw->de", point @ F, area)
    vol, eta, local, r = material
    gen = generators(np.zeros(3), 1)
    rate = gen[:, None, :3, 3] + mv(gen[:, None, :3, :3], eta)
    fields = local - rate[..., None] * r[..., None, :]

    def energy(i):
        tangent = v[i, :, None] + np.cross(w[i, :, None], eta)
        axes = fields + tangent[..., None] * r[..., None, :]
        images = rot[i, :, :, None] @ axes.reshape(16, len(t), -1, 3, 3)
        a, b, c = np.moveaxis(images.reshape(16, -1, 3, 3), -1, 0)
        normal = (np.stack([power(a), power(b), power(c)], axis=-1) - 1) / 2
        shear = 3.8e9 * np.sum(b * c, axis=-1) ** 2 + 5e9 * (
            np.sum(a * b, axis=-1) ** 2 + np.sum(a * c, axis=-1) ** 2
        )
        return np.sum((np.sum(normal * (normal @ NORMAL), axis=-1) + shear) * vol, axis=1) / 2

    return np.stack([np.array([energy(i) for i in range(len(v))]), work])


def differences(rows, h):
    a, b, c, d, e = rows
    dx = (8 * (d - b) - (e - a)) / (12 * h)
    ddx = (16 * ((d - c) + (b - c)) - ((e - c) + (a - c))) / (12 * h * h)
    return [(c[k, 0], dx[k], ddx[k]) for k in (0, 1)]
