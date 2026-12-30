"""Two derivatives of the material lines, the inertia and the work potentials."""

from unittest.mock import patch

import element
import numpy as np
from fields import ACC, SCALE, V, indices
from geometry import E, tr
from mechanics import LAW


def matrices(chain, t):
    extra = np.stack([(V[indices(i)[:12]] * SCALE).reshape(2, 6) for i in range(16)])
    with patch.object(element, "DIRECTIONS", np.concatenate((element.DIRECTIONS, extra))):
        left, log = element.interpolate(chain)
    return element.pose(left, log, t), log


def local(i, section, jet):
    pose, log = jet
    active = np.r_[0:78, 78 + i]
    p = pose[:, active, i]
    k = log[:, active, i].copy()
    k[0] -= section.k
    arm = np.column_stack((section.arm, np.ones(len(section.arm))))
    pos = p[:, :, section.times, :] @ arm[None, None, :, :, None]
    vel = k[:, :, None, :3, :] @ arm[None, None, :, :, None]
    a = vel * section.r[None, None, :, None, :]
    a[0] += section.u
    rot = p[:, :, section.times, :, :3]
    image = element.product(rot, a)
    fields = np.concatenate([pos, image], axis=-1)
    return fields[0, 0] + section.state, np.concatenate([fields[1, :12], section.skin]), fields[2]


def voigt(a):
    return np.stack(
        (
            a[..., 0, 0],
            a[..., 1, 1],
            a[..., 2, 2],
            a[..., 1, 2] + a[..., 2, 1],
            a[..., 0, 2] + a[..., 2, 0],
            a[..., 0, 1] + a[..., 1, 0],
        ),
        axis=-1,
    )


def polar(values):
    h = np.diag(values[:12])
    i, j = element.PAIRS
    h[i, j] = h[j, i] = (values[12:78] - values[i] - values[j]) / 2
    return np.pad(h, ((0, 24), (0, 24)))


def analytic(i, section, jet):
    x, dx, d2x = local(i, section, jet)
    w = section.vol
    f = x[..., 1:]
    df = dx[..., 1:]
    det = np.linalg.det(f)
    eps = voigt(tr(f) @ f - E) / 2
    de = voigt(tr(f) @ df)
    stress = (eps @ LAW) * w[:, None]
    tensor = stress[:, [[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
    energy = np.sum(eps * stress) / 2
    grad = np.einsum("dnj,nj->d", de, stress)

    def flat(a):
        return a.reshape(len(a), -1)

    hess = flat(de) @ flat((de @ LAW) * w[:, None]).T
    hess += flat(df) @ flat(df @ tensor).T
    hess += polar(np.einsum("knij,nij->k", d2x[..., 1:], f @ tensor))
    force = np.einsum("kni,ni->k", dx[..., 0], section.load)
    ext = np.sum(x[..., 0] * section.load)
    load_hess = polar(np.einsum("kni,ni->k", d2x[..., 0], section.load))
    mass = flat(dx[..., 0]) @ flat(dx[..., 0] * w[:, None] * 1600).T
    bias = np.einsum("kni,ni->k", dx[..., 0], d2x[-1, ..., 0] * w[:, None] * 1600)
    return {
        "mass": mass,
        "inertia": mass @ ACC[section.ids] + bias,
        "energy": energy,
        "internal": grad,
        "tangent": hess,
        "work": ext,
        "external": force,
        "load_tangent": load_hess,
    }, float(det.min())
