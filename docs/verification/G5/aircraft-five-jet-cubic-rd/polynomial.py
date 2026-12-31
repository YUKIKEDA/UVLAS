"""Collect tail force, follower area and positive-orientation polynomials."""

import horizontal
import jets
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from material import EYE, INDEX, ROT, D, W, strain, tr
from recover import S, local
from tangent import GRAD, H


def cross(x, y, u, v):
    return np.stack([np.cross(x, y), np.cross(u, y) + np.cross(x, v), np.cross(u, v)], axis=-1)


def determinant(f, b):
    abc = cross(f[..., 0], f[..., 1], b[..., 0], b[..., 1])
    det = np.zeros((*b.shape[:2], 4))
    det[..., :3] = np.einsum("...ij,...i->...j", abc, f[..., 2])
    det[..., 1:] += np.einsum("...ij,...i->...j", abc, b[..., 2])
    return det


def minimum(poly, powers):
    return (poly.reshape(-1, poly.shape[-1]) @ powers[: poly.shape[-1]]).min(axis=0)


def terms(g, v, powers):
    base = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = base[:, None] + H * D[:, None, None] * rate[:, None]
    span = EYE[1] - base[:, :, 2] * base[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    frame = np.stack([span, np.cross(base[:, :, 2], span), base[:, :, 2]], axis=-1)[:, None] @ ROT
    t = GRAD @ (np.linalg.inv(jac) @ frame)
    dv = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * H * W), float)
    a = tr(v[:, None, :, :, 0]) @ t
    b = tr(v[:, None, :, :, 1]) @ t
    f = frame + a

    def law(e):
        return ((strain(e) @ jets.LAW) * dv[..., None])[..., INDEX]

    s = law(tr(frame + a / 2) @ a)
    h = law(tr(f) @ b)
    k = law(tr(b) @ b / 2)
    stress = [f @ s, f @ h + b @ s, f @ k + b @ h, b @ k]
    inner = np.stack([(t @ tr(p)).sum(axis=1) for p in stress], axis=-1)
    ref = base + H * rate
    x, y = v[:, 3:6].sum(axis=1), v[:, 6:].sum(axis=1)
    face = cross(ref[:, :, 0] + x[:, :, 0], ref[:, :, 1] + y[:, :, 0], x[:, :, 1], y[:, :, 1])
    direction = np.cross(ref[:, :, 0], ref[:, :, 1])
    area = np.einsum("nij,ni->nj", face, direction)
    return (
        inner,
        -10 * g.area[:, None, None] * face,
        minimum(determinant(f, b), powers),
        minimum(area, powers),
    )


def strip_coeff(job):
    row, u, h, powers = job
    coords, _ = horizontal.kernels(16)
    transform = np.column_stack(spaces(tail.COMMON, "tail", row, 0))
    q = np.column_stack([u, h])
    state = transform @ np.vstack([q[local(row)], q[:S]]).reshape(1110, 6)
    out = np.zeros((1595, 3, 7))
    det = orient = np.full(powers.shape[1], np.inf)
    pos = 0
    for p in range(5):
        with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
            keys, q = src["keys"], src["q"]
        size = q.shape[1]
        sl = slice(pos, pos + size)
        pos = sl.stop
        for cell in range(16):
            g, x, y, dx, dy, _ = coords(row, p, cell)
            phi = basis(keys, q, cell, x, y, du=dx, dv=dy, g=g)
            v = (phi @ state[sl]).reshape(len(x), 9, 3, 2)
            inner, ext, d, o = terms(g, v, powers)
            det = np.minimum(det, d)
            orient = np.minimum(orient, o)
            out[sl, :, :4] += (phi.reshape(-1, size).T @ inner.reshape(-1, 12)).reshape(size, 3, 4)
            out[sl, :, 4:] += (phi[:, :3].sum(axis=1).T @ ext.reshape(-1, 9)).reshape(size, 3, 3)
    return (transform.T @ out.reshape(1595, -1)).reshape(-1, 7), det, orient
