"""Six finite motions in the supported beam, PG and auxiliary coordinates."""

from types import SimpleNamespace
from unittest.mock import patch

import direct
import numpy as np
from geometry import F, generators, mv, tr
from motion import closed
from points import STEPS, extrapolate, integrate
from pullback import timeline

FIRST, SECOND = np.triu_indices(3, 1)
TEST = np.vstack([np.eye(3), np.eye(3)[FIRST] + np.eye(3)[SECOND]])


def paths(chain, q):
    a = np.vstack([np.zeros((1, 6)), q[:96, 0].reshape(16, 6)]) * 0.075
    a[:, 3:] /= 0.075
    axes = a[np.arange(16)[:, None] + [0, 1]]
    with patch.object(direct, "DIRECTIONS", axes):
        return {
            k: tuple(
                u[np.arange(16), np.arange(16)]
                for u in direct.samples(chain, timeline(), k * 0.0005)
            )
            for k in STEPS
        }


def polar(v):
    f, k = extrapolate(v)
    mat = np.diag(k[:3])
    mat[FIRST, SECOND] = mat[SECOND, FIRST] = (k[3:] - k[FIRST] - k[SECOND]) / 2
    return v[0][0], f[:3], mat


def sample(g, m, q, poses):
    i = g.row[0]
    base, _ = closed(g, np.zeros(3))
    r = tr(base[:, :3, :3])
    arm = mv(
        r[:, None], g.p[:, None] + g.n[:, None] * (m.d * 0.001)[:, None] - base[:, None, :3, 3]
    )
    gen = generators(np.zeros(3), 1)[i]
    change = arm @ gen[:3, :3].T + gen[:3, 3]
    rate = m.pull[:, :, 0, :]
    axes = r[:, None] @ m.frame - change[..., None] * rate[:, :, None]
    offset = 6 if i == 0 else 12
    shifts = np.einsum("nrs,sij->jnir", g.shape, q[offset:].reshape(-1, 3, 4))
    pos = np.einsum("knia,za->knzi", shifts[:, :, :, :3], m.basis)
    grad = shifts[:, :, None] @ m.grad
    skin = TEST[:, 1:]
    dp = np.einsum("bk,knzi->bnzi", skin, pos[1:3])
    dg = np.einsum("bk,knzij->bnzij", skin, grad[1:3])

    def evaluate(k):
        v, w, p, rot = (x[i] for x in poses[k])
        tangent = v + np.cross(w, arm)
        u = rot[g.station, None]
        y = u @ (axes + tangent[..., None] * rate[:, :, None])
        return p[g.station, None] + mv(u, arm) + pos[3], y + grad[3]

    x, y = evaluate(0)
    power = {}
    load = {}
    xyz = {}
    for k in STEPS:
        h = k * 0.0005
        a, b = evaluate(k)
        beam = TEST[:, 0, None, None, None]
        loc = x + beam * (a - x) + h * dp
        image = y + beam[..., None] * (b - y) + h * dg
        xyz[k] = loc[:3].reshape(3, -1, 3)
        power[k] = integrate(SimpleNamespace(vol=m.vol.ravel()), image.reshape(6, -1, 3, 3))
        load[k] = np.einsum("bnzi,nz,i->b", loc, m.vol * 1600, F)
    vel, _ = extrapolate(xyz)
    mass = np.einsum("inj,knj,n->ik", vel, vel, 1600 * m.vol.ravel())
    energy, internal, tangent = polar(power)
    work, external, load_tangent = polar(load)
    return {
        "mass": mass,
        "energy": energy,
        "internal": internal,
        "tangent": tangent,
        "work": work,
        "external": external,
        "load_tangent": load_tangent,
    }
