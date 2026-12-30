"""Separate three-dimensional Ritz solve using tensor cells and ply interfaces."""

import json
import sys

import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss
from scipy.linalg import cho_solve_banded, cholesky_banded, expm, expm_frechet, logm

SWEEP = np.tan(np.deg2rad(20))
SLOPE = SWEEP - 1 / 24
SCALE = np.sqrt(1 + SLOPE**2)
STEP = 1e-24


def unit(v):
    return v / np.sqrt(np.sum(v * v, axis=-1, keepdims=True))


def normal(a, y):
    slope = (0.4 - y / 6 - 2 * a) / 5
    return unit(np.stack([-slope, SWEEP * slope + a / 30 - 0.04, np.ones_like(slope)], axis=-1))


def wing(t, w, d):
    y = 0.075 * t
    c = 0.4 - y / 6
    s = c / 4 - w * SCALE
    a = s
    for _ in range(12):
        n = normal(a, y)
        a = s + 0.0005 * (n[..., 0] - SLOPE * n[..., 1])
    center = np.stack([SWEEP * y + a, y + 0 * a, 0.04 * y + a * (c - a) / 5], axis=-1)
    return center + (0.001 * (d - 0.5))[..., None] * normal(a, y)


def grid(t):
    y = 0.075 * t
    c = 0.4 - y / 6

    def edge(a):
        n = normal(a, y)
        return (c / 4 - a + 0.0005 * (n[..., 0] - SLOPE * n[..., 1])) / SCALE

    left = edge(c) + 0.002
    right = edge(c * 0) - 0.002
    return [-0.002 + u * left for u in (1, 0.25, 1 / 32, 0)] + [
        0.002 + u * right for u in (0, 1 / 32, 0.25, 1)
    ]


def reference(t):
    p = wing(t, 0.0, np.array(0.0))
    axis = unit(wing(t + 1j * STEP, 0.0, np.array(0.0)).imag / STEP)
    vertical = unit(np.array([0.0, 0.0, 1.0]) - axis * axis[2])
    matrix = np.eye(4)
    matrix[:3, :3] = np.column_stack([axis, np.cross(vertical, axis), vertical])
    matrix[:3, 3] = p - [0, 0, 0.0125]
    return matrix


def transforms(stations):
    root = reference(0.0)
    k = logm(np.linalg.solve(root, reference(1.0)))
    if np.iscomplexobj(k):
        raise ValueError("frame branch")
    length = np.linalg.norm(k[:3, 3])
    directions = np.zeros((2, 4, 4))
    directions[0, 2, 1] = length * 0.002
    directions[0, 1, 2] = -directions[0, 2, 1]
    directions[1, 0, 2] = length * 0.0002
    directions[1, 2, 0] = -directions[1, 0, 2]
    values = []
    rates = []
    for t in stations:
        frame = root @ expm(t * k)
        inv = np.linalg.inv(frame)
        values.append(
            [root @ expm_frechet(t * k, t * u, compute_expm=False) @ inv for u in directions]
        )
        rates.append(frame @ directions @ inv)
    return np.array(values)[:, :, :3], np.array(rates)[:, :, :3]


def motion(h, x):
    return np.einsum("ndij,nj->ndi", h, np.column_stack((x, np.ones(len(x)))))


def basis(p, extra):
    knots = np.linspace(0, 1, p + 1)
    x, w = leggauss(p + 2 + extra)
    t = (x + 1) / 2
    polys = []
    for j, k in enumerate(knots):
        f = Polynomial.fromroots(np.delete(knots, j))
        polys.append(f / f(k))
    return (
        t,
        w / 2,
        np.column_stack([f(t) for f in polys]),
        np.column_stack([f.deriv()(t) for f in polys]),
    )


def tensor(p, z, extra):
    x, w, v, d = basis(p, extra)
    a, b, c, e = basis(z, extra)
    i, j, h = np.indices((len(x), len(x), len(a))).reshape(3, -1)

    def combine(u, s, r):
        return np.einsum("ni,nj,nk->nijk", u[i], s[j], r[h]).reshape(len(i), -1)

    deriv = np.stack([combine(d, v, c), combine(v, d, c), combine(v, v, e)], axis=-1)
    return x[i], x[j], a[h], w[i] * w[j] * b[h], deriv, transforms(x)[1][i]


def material():
    compliance = np.diag(1 / np.array([135e9, 10e9, 10e9, 3.8e9, 5e9, 5e9]))
    for i, j, nu in [(0, 1, 0.3), (0, 2, 0.3), (1, 2, 0.35)]:
        compliance[i, j] = compliance[j, i] = -nu * compliance[i, i]
    return np.linalg.inv(compliance)


def cell(data, j, layer, law):
    t, s, r, weights, derivatives, speed = data

    def map_point(a, b, c):
        w = grid(a)
        return wing(a, w[j] * (1 - b) + w[j + 1] * b, (layer + c) / 8)

    point = map_point(t, s, r)
    jac = (
        np.stack(
            [
                map_point(t + 1j * STEP, s, r).imag,
                map_point(t, s + 1j * STEP, r).imag,
                map_point(t, s, r + 1j * STEP).imag,
            ],
            axis=-1,
        )
        / STEP
    )
    vol = weights * np.linalg.det(jac)
    if np.min(vol) <= 0:
        raise ValueError("orientation")
    n = unit(jac[:, :, 2])
    axis = unit(np.array([0.0, 1.0, 0.0]) - n * n[:, 1, None])
    angle = np.deg2rad([0, 45, -45, 90, 90, -45, 45, 0][layer])
    fiber = np.cos(angle) * axis + np.sin(angle) * np.cross(n, axis)
    frame = np.stack([fiber, np.cross(n, fiber), n], axis=2)
    pull = np.linalg.solve(jac, frame)
    grad = derivatives @ pull
    modes = (frame[:, None, :, :, None] * grad[:, :, None, None, :]).reshape(len(t), -1, 3, 3)
    # The rigid skew part of the prescribed spatial gradient has zero symmetric part.
    velocity = motion(speed, point) @ frame
    prescribed = velocity[:, :, :, None] * pull[:, None, 0, None, :]
    all_modes = np.concatenate([modes, prescribed], axis=1)
    sym = all_modes + all_modes.swapaxes(2, 3)
    b = sym[:, :, [0, 1, 2, 1, 0, 0], [0, 1, 2, 2, 2, 1]] * [0.5, 0.5, 0.5, 1, 1, 1]
    weighted = (b * np.sqrt(vol[:, None, None])).transpose(1, 0, 2).copy()
    flat = weighted.reshape(weighted.shape[0], -1)
    return flat @ (weighted @ law).reshape(flat.shape).T


def solve(p, z, extra=0):
    layout = np.ones((7 * p + 1, p + 1, 8 * z + 1, 3), dtype=bool)
    layout[:, 0] = False
    layout[3 * p : 4 * p + 1, :, 0] = False
    n = int(layout.sum())
    ids = np.full(layout.shape, -1)
    ids[layout] = np.arange(n)
    data = tensor(p, z, extra)
    law = material()
    width = (p + 1) * p * (8 * z + 1) * 3
    band = np.zeros((width, n), order="F")
    apply = np.zeros((n, 2))
    locked = np.zeros((2, 2))
    for j in range(7):
        for layer in range(8):
            k = cell(data, j, layer, law)
            index = (
                ids[j * p : (j + 1) * p + 1, :, layer * z : (layer + 1) * z + 1]
                .transpose(1, 0, 2, 3)
                .ravel()
            )
            a, b = np.tril_indices(len(index))
            # Local order groups span first; the solver groups width first.
            valid = (index[a] >= 0) & (index[b] >= 0)
            a, b = a[valid], b[valid]
            u, v = index[a], index[b]
            band[abs(u - v), np.minimum(u, v)] += k[a, b]
            free = index >= 0
            apply[index[free]] += k[:-2, -2:][free]
            locked += k[-2:, -2:]
    scale = np.sqrt(band[0])
    scaled = band.copy()
    for i in range(width):
        scaled[i, : n - i] /= scale[i:] * scale[: n - i]
    factor = cholesky_banded(scaled, lower=True, overwrite_ab=True)
    x = cho_solve_banded((factor, True), -apply / scale[:, None]) / scale[:, None]
    residual = apply + band[0, :, None] * x
    for i in range(1, width):
        residual[:-i] += band[i, :-i, None] * x[i:]
        residual[i:] += band[i, :-i, None] * x[:-i]
    k = locked + apply.T @ x + x.T @ residual
    t = np.ones(2)
    points = wing(t, np.array([grid(t)[-1][0], grid(t)[0][1]]), np.full(2, 0.5))
    tip = motion(transforms(t)[0], points)
    correction = x[ids[[-1, 0], -1, 4 * z]].transpose(0, 2, 1)
    result = {
        "order": [p, z, extra],
        "dofs": n,
        "residual": (
            np.linalg.norm(residual, axis=0) / (1e-12 + 1e-7 * np.linalg.norm(apply, axis=0))
        ).tolist(),
        "stiffness": np.diag(k).tolist(),
        "locked": np.diag(locked).tolist(),
        "tip": (tip + correction).transpose(1, 0, 2).reshape(2, 6).tolist(),
    }
    print(result, file=sys.stderr, flush=True)
    return result


def run():
    t, w = np.meshgrid([0.5, 1.0], [-0.002, 0.0, 0.002], indexing="ij")
    trace = motion(transforms(t.ravel())[0], wing(t.ravel(), w.ravel(), np.array(0.0)))
    rows = [solve(p, 1) for p in (3, 4, 5)] + [solve(5, 2), solve(5, 2, 1)]
    return {"trace": trace.tolist(), "rows": rows}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
