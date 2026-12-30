"""Independent finite motions, point velocities and energy differences."""

from unittest.mock import patch

import direct
import element
import numpy as np
from fields import ACC, SCALE, V, indices
from mechanics import NORMAL

PAIR = np.triu_indices(36, 1)
TESTS = np.vstack([np.eye(36), np.eye(36)[PAIR[0]] + np.eye(36)[PAIR[1]]])
STEPS = (-4, -2, -1, 0, 1, 2, 4)


def motions(chain, t):
    poses = {}
    for m in STEPS:
        h = 0.0005 * m
        path = V + h * ACC / 2
        extra = np.stack([(path[indices(i)[:12]] * SCALE).reshape(2, 6) for i in range(16)])
        with patch.object(
            direct, "DIRECTIONS", np.concatenate([element.DIRECTIONS, np.zeros((1, 2, 6)), extra])
        ):
            poses[m] = direct.samples(chain, t, h)
    return poses


def slots():
    beam = element.DIRECTIONS.reshape(-1, 12) / SCALE
    lookup = {tuple(a): i for i, a in enumerate(beam)}
    lookup[(0,) * 12] = 78
    return np.array([lookup[tuple(a)] for a in TESTS[:, :12]])


def integrate(g, image):
    a, b, c = image.transpose(3, 2, 0, 1)

    def dot(u, v):
        return u[0] * v[0] + u[1] * v[1] + u[2] * v[2]

    n = np.stack([dot(a, a), dot(b, b), dot(c, c)], axis=-1)
    n = (n - 1) / 2
    shear = 3.8e9 * dot(b, c) ** 2 + 5e9 * (dot(a, b) ** 2 + dot(a, c) ** 2)
    return ((n * (n @ NORMAL)).sum(axis=-1) + shear) @ g.vol / 2


def point_values(i, g, pose, h):
    active = np.r_[0:79, 79 + i]
    v, w, p, r = [x[active, i] for x in pose]
    rot = r[:, g.times]
    x = p[:, g.times] + (rot @ g.arm[..., None])[..., 0] + g.state[..., 0]
    tangent = v[:79, None] + np.cross(w[:79, None], g.arm)
    axes = g.fields + tangent[..., None] * g.r[:, None, :]
    images = rot[:79] @ axes + g.state[..., 1:]
    path = V[g.ids[12:]] + h * ACC[g.ids[12:]] / 2
    final = x[-1] + h * np.einsum("i,inj->nj", path, g.skin[..., 0])
    xyz = np.concatenate((x[:12], x[78] + h * g.skin[..., 0], final[None]))
    work = []
    energy = []
    slot = slots()
    for a in range(0, len(slot), 12):
        idx = slot[a : a + 12]
        u = TESTS[a : a + 12, 12:]
        shift = (u @ g.skin.reshape(24, -1)).reshape(len(u), *g.state.shape) * h
        work.append(np.einsum("dnj,nj->d", x[idx] + shift[..., 0], g.load))
        energy.append(integrate(g, images[idx] + shift[..., 1:]))
    return xyz, np.concatenate(energy), np.concatenate(work)


def derivative(rows, h):
    a, b, c, d, e = rows
    return (8 * (d - b) - (e - a)) / (12 * h), (16 * ((d - c) + (b - c)) - ((e - c) + (a - c))) / (
        12 * h * h
    )


def extrapolate(values):
    def diff(j):
        return derivative([values[k * j] for k in range(-2, 3)], 0.0005 * j)

    return [(16 * y - x) / 15 for x, y in zip(diff(2), diff(1), strict=True)]


def recover(values):
    first, second = extrapolate(values)
    i, j = PAIR
    h = np.diag(second[:36])
    h[i, j] = h[j, i] = (second[36:] - second[i] - second[j]) / 2
    return values[0][0], first[:36], h


def compare(i, g, poses):
    samples = {m: point_values(i, g, pose, 0.0005 * m) for m, pose in poses.items()}
    velocity, acceleration = extrapolate({m: data[0] for m, data in samples.items()})
    op = velocity[:36].reshape(36, -1)
    weighted = (velocity[:36] * g.vol[:, None] * 1600).reshape(36, -1)
    energy, internal, tangent = recover({m: data[1] for m, data in samples.items()})
    work, external, load_tangent = recover({m: data[2] for m, data in samples.items()})
    return {
        "mass": weighted @ op.T,
        "inertia": weighted @ acceleration[-1].ravel(),
        "energy": energy,
        "internal": internal,
        "tangent": tangent,
        "work": work,
        "external": external,
        "load_tangent": load_tangent,
    }
