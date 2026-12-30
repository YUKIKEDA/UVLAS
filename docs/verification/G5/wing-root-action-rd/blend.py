"""Analytic and complex-step weights for independent material-line motion."""

from types import SimpleNamespace
from unittest.mock import patch

import action
import numpy as np
import probe
import pullback
from geometry import SCALE, B, F, K, generators, mv, tr
from motion import closed
from points import STEPS, extrapolate, integrate

B0 = K - 13 / 120
H = 0.075
G = 1 + B0**2
BASE = pullback.linearize


def gradient(g):
    x, y = g.p[:, :2].T
    a = x - 0.1 - B * y - 0.002 * SCALE
    span = 0.16 + (B0 - B) * y - 0.0004 * np.sqrt(G) - 0.002 * SCALE
    r = np.clip(a / span, 0.0, 1.0)
    s = r * r * (3 - 2 * r)
    d = H * (1 - g.t)
    length = (y + B0 * (x - 0.26)) / G
    den = d * d + length * length

    def direction(line, rate):
        dx, dy = line[:, :2].T
        dr = (dx - (B + r * (B0 - B)) * dy) / span
        dl = (dy + B0 * dx) / G
        return (
            6 * r * (1 - r) * dr * d * d / den
            - 2 * s * d * length * (rate * H * length + d * dl) / den**2
        )

    return s * d * d / den, direction(g.pt, 1), direction(g.pw, 0)


def modified(g, series):
    x, dx, d2 = BASE(g, series)
    a, b, c = gradient(g)
    # Weight all through-thickness coefficients before material derivatives.
    zero = np.zeros_like(g.n)
    root = np.stack(
        (g.p, 0.001 * g.n, zero, g.pt, 0.001 * g.nt, zero, g.pw, 0.001 * g.nw, zero), axis=-1
    )
    x -= root
    for part in (x, dx, d2):
        raw = part[..., :3].copy()
        part[...] *= 1 - a[:, None, None]
        part[..., 3:6] -= b[:, None, None] * raw
        part[..., 6:] -= c[:, None, None] * raw
    x += root
    return x, dx, d2


def apply(g, m, jet, q):
    if g.row[0]:
        return action.apply(g, m, jet, q)
    with patch.object(pullback, "linearize", modified):
        return action.apply(g, m, jet, q)


def independent(g, m):
    def value(x, y, t):
        left = 0.1 + B * y + 0.002 * SCALE
        right = 0.26 + B0 * y - 0.0004 * np.hypot(1, B0)
        r = (x - left) / (right - left)
        u = np.where(r.real < 0, 0, np.where(r.real > 1, 1, r))
        length = y + B0 * (x - 0.26 - B0 * y) / G
        return (3 * u**2 - 2 * u**3) / (1 + (length / (H - H * t)) ** 2)

    x, y = g.p[:, :2].T
    step = 1.0e-20j
    dt = value(x + step * g.pt[:, 0], y + step * g.pt[:, 1], g.t + step).imag / step.imag
    dw = value(x + step * g.pw[:, 0], y + step * g.pw[:, 1], g.t).imag / step.imag
    w = value(x, y, g.t)
    grad = dt[:, None, None] * m.pull[:, :, 0, :] + dw[:, None, None] * m.pull[:, :, 1, :]
    return w[:, None, None], grad


def material_lines(g, m):
    w, dw = independent(g, m)
    base, _ = closed(g, np.zeros(3))
    r = tr(base[:, :3, :3])
    points = g.p[:, None] + g.n[:, None] * (m.d * 0.001)[:, None]
    arm = mv(r[:, None], points - base[:, None, :3, 3])
    gen = generators(np.zeros(3), 1)[0]
    change = arm @ gen[:3, :3].T + gen[:3, 3]
    rate = m.pull[:, :, 0, :]
    axes = r[:, None] @ m.frame - change[..., None] * rate[:, :, None]

    def at(pose):
        v, omega, p, rot = pose
        tangent = v + np.cross(omega, arm)
        u = rot[g.station, None]
        y = u @ (axes + tangent[..., None] * rate[:, :, None])
        loc = p[g.station, None] + mv(u, arm)
        return loc + w * (points - loc), y + w[..., None] * (m.frame - y) + (points - loc)[
            ..., None
        ] * dw[:, :, None]

    return at


def check(g, m, q, poses, lines):
    shifts = np.einsum("nrs,sij->jnir", g.shape, q[6:].reshape(-1, 3, 4))
    pos = np.einsum("knia,za->knzi", shifts[:, :, :, :3], m.basis)
    grad = shifts[:, :, None] @ m.grad
    dp = np.einsum("bk,knzi->bnzi", probe.TEST[:, 1:], pos[1:3])
    dg = np.einsum("bk,knzij->bnzij", probe.TEST[:, 1:], grad[1:3])
    values = {k: lines(tuple(x[0] for x in pose)) for k, pose in poses.items()}
    x, y = values[0]
    power, load, xyz = {}, {}, {}
    beam = probe.TEST[:, 0, None, None, None]
    for k, (a, b) in values.items():
        h = k * 0.0005
        loc = x + pos[3] + beam * (a - x) + h * dp
        image = y + grad[3] + beam[..., None] * (b - y) + h * dg
        xyz[k] = loc[:3].reshape(3, -1, 3)
        power[k] = integrate(SimpleNamespace(vol=m.vol.ravel()), image.reshape(6, -1, 3, 3))
        load[k] = np.einsum("bnzi,nz,i->b", loc, m.vol * 1600, F)
    vel, acc = extrapolate(xyz)
    mass = np.einsum("inj,knj,n->ik", vel, vel, 1600 * m.vol.ravel())
    bias = np.einsum("inj,nj,n->i", vel, acc[0], 1600 * m.vol.ravel())
    e, f, k = probe.polar(power)
    work, ext, dk = probe.polar(load)
    return {
        "mass": mass,
        "energy": e,
        "internal": f,
        "tangent": k,
        "work": work,
        "external": ext,
        "load_tangent": dk,
        "bias": bias,
    }


def power(m, poses, skin, lines):
    positions, energies = {}, {}
    for k, pose in poses.items():
        h = k * 0.0005
        delta = skin[0] + h * (skin[1] + h * skin[2] / 2)
        loc, image = lines(pose)
        positions[k] = loc + m.basis @ tr(delta[:, :, :3])
        if k in STEPS:
            image += delta[:, None] @ m.grad
            strain = integrate(SimpleNamespace(vol=m.vol.ravel()), image.reshape(1, -1, 3, 3))[0]
            work = np.sum((positions[k] @ F) * m.vol) * 1600
            energies[k] = [strain, work]
    result = {}
    for k in STEPS:
        vel, _ = extrapolate({j: positions[k + j] for j in STEPS})
        kin = 800 * np.sum(np.sum(vel**2, axis=-1) * m.vol)
        result[k] = np.array([kin, *energies[k]])
    return extrapolate(result)[0]
