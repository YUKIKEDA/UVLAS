"""Analytic through-thickness strain, nodal pullback and surface dead load."""

import nodes
import numpy as np
from geometry import HALF, SCALE, B, E, F, generators, initialize, mv, normal, tr
from mechanics import LAW
from motion import closed, product
from numpy.polynomial.legendre import leggauss

PAIRS = np.triu_indices(12, 1)
DIRECTIONS = np.vstack([np.eye(12), np.eye(12)[PAIRS[0]] + np.eye(12)[PAIRS[1]]])
DIRECTIONS = DIRECTIONS.reshape(-1, 2, 6) * 0.075
DIRECTIONS[:, :, 3:] /= 0.075


def interpolate(chain):
    basic = chain[np.arange(16)[:, None] + [0, 1]]
    initial = np.broadcast_to(basic, (len(DIRECTIONS), *basic.shape))
    first = np.zeros_like(initial)
    second = np.zeros_like(first)
    spin = nodes.skew(DIRECTIONS[:, None, :, 3:])
    first[..., :3, :3] = basic[..., :3, :3] @ spin
    first[..., :3, 3] = DIRECTIONS[:, None, :, :3]
    second[..., :3, :3] = first[..., :3, :3] @ spin
    left, right = np.moveaxis(np.stack([initial, first, second]), 3, 0)
    inv = np.zeros_like(left)
    inv[0] = np.linalg.inv(left[0])
    inv[1] = -inv[0] @ left[1] @ inv[0]
    inv[2] = -inv[0] @ (left[2] @ inv[0] + 2 * left[1] @ inv[1])
    relative = product(inv, right)
    relative[0] -= np.eye(4)
    term = relative
    log = term.copy()
    for j in range(2, 25):
        term = product(term, relative)
        log += (-1) ** (j + 1) * term / j
    return left, log


def pose(left, log, t):
    result = []
    for u in t:
        term = left
        value = left.copy()
        for j in range(1, 25):
            term = product(term, log) * (u / j)
            value += term
        result.append(value)
    return np.stack(result, axis=3)[..., :3, :]


def quadrature(order, bond):
    nt, nw, _ = order
    x, dt = leggauss(nt)
    w, dw = leggauss(nw)
    row, i, j = np.indices((16, nt, nw)).reshape(3, -1)
    t = (x + 1) / 2
    y = 0.075 * (row + t[i])
    c = 0.4 - y / 6

    def bound(a):
        n = normal(a, y)
        return (c / 4 - a + HALF * (n[:, 0] - B * n[:, 1])) / SCALE

    low, high = (-0.002, 0.002) if bond else (bound(c), bound(c * 0))
    grid = initialize(row, t[i], low + (high - low) * (w[j] + 1) / 2)
    grid.weights = dt[i] * dw[j] * (high - low) / 4
    grid.ref, _ = closed(grid, np.zeros(3))
    grid.tspan = t
    grid.order = order
    return grid


def surface(g):
    u = mv(tr(g.ref[:, :3, :3]), g.p - g.ref[:, :3, 3])
    w = g.weights * np.linalg.norm(np.cross(g.pt, g.pw), axis=1)
    return np.column_stack((u, np.ones(len(w)))).reshape(16, len(g.tspan), -1, 4), w.reshape(
        16, len(g.tspan), -1
    )


def volume(g):
    nz = g.order[2]
    z, weights = leggauss(nz)
    values = []
    for layer, angle in enumerate((0, 45, -45, 90, 90, -45, 45, 0)):
        a = np.deg2rad(angle)
        c, s = np.cos(a), np.sin(a)
        axes = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
        for x, w in zip(z, weights, strict=True):
            h = (layer + (x + 1) / 2) * 0.000125
            jac = np.stack([g.pt + h * g.nt, g.pw + h * g.nw, g.n], axis=-1)
            vol = g.weights * w * 0.0000625 * np.linalg.det(jac)
            eta = mv(tr(g.ref[:, :3, :3]), g.p + h * g.n - g.ref[:, :3, 3])
            local = tr(g.ref[:, :3, :3]) @ axes
            r = np.linalg.solve(jac, axes)[:, 0]
            if np.min(vol) <= 0:
                raise ValueError("volume")
            values.append((vol, eta, local, r))
    return tuple(
        np.stack(field, axis=1).reshape(16, -1, *field[0].shape[1:])
        for field in zip(*values, strict=True)
    )


def strain_grad(r):
    a, b, c = np.moveaxis(r, -1, 0)
    z = a * 0
    return np.stack([a, z, z, z, b, z, z, z, c, z, c, b, c, z, a, b, a, z], axis=-1).reshape(
        *a.shape, 6, 3
    )


def internal(log, material):
    vol, eta, axes, r = material
    base = generators(np.zeros(3), 1)
    twist = np.concatenate([log[..., :3, 3], log[..., [2, 0, 1], [1, 2, 0]]], axis=-1)
    twist[0] -= np.concatenate([base[:, :3, 3], base[:, [2, 0, 1], [1, 2, 0]]], axis=-1)
    op = np.concatenate([np.broadcast_to(E, axes.shape), -nodes.skew(eta)], axis=-1)
    v = mv(op, twist[0, 0, :, None, :])
    det = 1 + np.sum(mv(axes, r) * v, axis=-1)
    transform = strain_grad(r)
    material_change = mv(tr(axes), v) + r * np.sum(v * v, axis=-1, keepdims=True) / 2
    strain = mv(transform, material_change)
    stress = strain @ LAW * vol[..., None]
    de = transform @ (tr(axes) + r[..., None] * v[..., None, :]) @ op
    value = np.einsum("eni,eni->e", strain, stress) / 2
    grad = np.einsum("eni,enij->ej", stress, de)
    scalar = np.sum(stress * mv(transform, r), axis=-1)
    hess = np.einsum("enki,enkj->eij", de, (LAW @ de) * vol[..., None, None])
    hess += np.einsum("enki,enkj->eij", op, op * scalar[..., None, None])
    first = np.einsum("ei,dei->de", grad, twist[1])
    intrinsic = np.einsum("eij,dei,dej->de", hess, twist[1], twist[1])
    second = intrinsic + np.einsum("ei,dei->de", grad, twist[2])
    return value, first, second, intrinsic, float(np.min(det))


def external(left, log, t, data):
    eta, w = data
    mapped = pose(left, log, t)
    moment = np.einsum("etw,etwi->eti", w, eta)
    work = np.einsum("kdetij,etj,i->kde", mapped, moment, F)
    return work[0, 0], work[1], work[2]
