"""Physical lower-face coordinates and constant-twist reference segments."""

from types import SimpleNamespace

import numpy as np
from numpy.polynomial.legendre import leggauss

K = float.fromhex("0x1.74b49cf3902d4p-2")
B = K - 1 / 24
SCALE = np.hypot(B, 1)
HALF = 0.0005
E = np.eye(3)
D = np.array([1.0, -0.6, 0.5])
A = np.array([-0.3, 0.4, 0.2])
F = np.array([3.0, -4.0, 7.0])
ROT = np.array([[0.0, -1, 0], [1, 0, 0], [0, 0, 1]])
SHIFT = np.array([0.2, -0.1, 0.4])


def mv(a, b):
    return (a @ b[..., None])[..., 0]


def tr(a):
    return np.swapaxes(a, -1, -2)


def normal(a, v):
    p = 0.2 * (0.4 - v / 6 - 2 * a)
    q = 0.04 - K * p - a / 30
    length = np.sqrt(1 + p * p + q * q)
    return np.stack((-p, -q, np.ones_like(p)), axis=-1) / length[..., None]


def boundary(v):
    n = normal((0.4 - v / 6) / 4, v)
    return HALF * (n[..., 0] - B * n[..., 1]) / SCALE


def face(v, w):
    c = 0.4 - v / 6
    target = c / 4 - w * SCALE
    a = target
    for _ in range(7):
        n = normal(a, v)
        a = target + HALF * (n[..., 0] - B * n[..., 1])
    n = normal(a, v)
    r = np.stack((a + K * v, v, 0.04 * v + 0.2 * a * (c - a)), axis=-1)
    p = r - HALF * n

    def dn(g):
        return (g - (n @ g)[..., None] * n) * n[..., 2:]

    na = dn(np.array([0.4, 1 / 30 - 0.4 * K, 0]))
    ny = dn(np.array([1 / 30, -K / 30, 0]))
    pa = E[0] + (0.2 * (c - 2 * a))[..., None] * E[2] - HALF * na
    py = K * E[0] + E[1] + (0.04 - a / 30)[..., None] * E[2] - HALF * ny
    derivative = pa[..., 0] - B * pa[..., 1]
    at = -0.075 * (py[..., 0] - B * py[..., 1]) / derivative
    aw = -SCALE / derivative
    return (
        p,
        n,
        0.075 * py + pa * at[..., None],
        pa * aw[..., None],
        0.075 * ny + na * at[..., None],
        na * aw[..., None],
    )


def initialize(row, t, w):
    p, n, pt, pw, nt, nw = face(0.075 * (row + t), w)
    x = np.clip((np.abs(w) - 0.002) / 0.004, 0, 1)
    chi = 1 - x**3 * (10 - 15 * x + 6 * x * x)
    slope = -7500 * x * x * (1 - x) ** 2 * np.sign(w)
    span = E[1] - n * n[:, 1:2]
    span /= np.linalg.norm(span, axis=1)[:, None]
    axes = np.stack([span, np.cross(n, span), n], axis=-1)
    return SimpleNamespace(
        row=row,
        t=t,
        w=w,
        p=p,
        n=n,
        pt=pt,
        pw=pw,
        nt=nt,
        nw=nw,
        axes=axes,
        chi=chi[:, None],
        slope=slope[:, None],
    )


def grid(order, layers):
    xi, weights = leggauss(order)
    j, t, i, k = np.indices((16, order, 4, order)).reshape(4, -1)
    row = j.astype(int)
    u = (xi[t] + 1) / 2
    split = boundary(0.075 * (row + u))
    cuts = np.stack(
        [0 * split - 0.006, 0 * split - 0.002, split, 0 * split + 0.002, 0 * split + 0.006]
    )
    index = np.arange(len(row))
    a, b = cuts[i, index], cuts[i + 1, index]
    g = initialize(row, u, a + (b - a) * (xi[k] + 1) / 2)
    g.area = (b - a) * weights[t] * weights[k] / 4
    g.contact = g.area * (abs(g.w) <= 0.002) * np.linalg.norm(np.cross(g.pt, g.pw), axis=1)
    g.depth = []
    z, dz = leggauss(layers)
    for layer, degrees in enumerate([0, 45, -45, 90, 90, -45, 45, 0]):
        angle = np.deg2rad(degrees)
        c, s = np.cos(angle), np.sin(angle)
        axes = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for sample, weight in zip(z, dz, strict=True):
            g.depth.append(((layer + (1 + sample) / 2) * 0.000125, weight * 0.0000625, axes))
    return g


def frames():
    y = np.arange(17) * 0.075
    p, n, *_ = face(y, y * 0)
    p[:, 2] -= 0.0125
    wide = np.array([-1.0, B, 0]) / SCALE
    axis = np.cross(wide, n)
    axis /= np.linalg.norm(axis, axis=1)[:, None]
    r = np.stack([axis, np.broadcast_to(wide, axis.shape), np.cross(axis, wide)], axis=-1)
    rel = tr(r[:-1]) @ r[1:]
    angle = np.arctan2(rel[:, 0, 2], rel[:, 0, 0])
    chord = mv(tr(r[:-1]), np.diff(p, axis=0))
    # Invert the integral of the in-plane rotation by a half-angle rotation.
    c = np.cos(angle / 2) / np.sinc(angle / (2 * np.pi))
    linear = chord.copy()
    linear[:, 0] = c * chord[:, 0] - angle / 2 * chord[:, 2]
    linear[:, 2] = c * chord[:, 2] + angle / 2 * chord[:, 0]
    nodes = np.broadcast_to(np.eye(4), (17, 4, 4)).copy()
    nodes[:, :3, :3] = r
    nodes[:, :3, 3] = p
    return nodes, angle, linear


NODES, ANGLE, LINEAR = frames()
LENGTH = np.linalg.norm(LINEAR, axis=1)


def generators(q, base):
    g = np.zeros((16, 4, 4))
    a = 0.002 * q[0] * LENGTH
    b = ANGLE * base + 0.0002 * q[1] * LENGTH
    g[:, 0, 2], g[:, 2, 0] = b, -b
    g[:, 1, 2], g[:, 2, 1] = -a, a
    g[:, :3, 3] = LINEAR * base
    return g
