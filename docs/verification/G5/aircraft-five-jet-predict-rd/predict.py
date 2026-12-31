"""Collect the quadratic and cubic coefficients of the full-load residual."""

import horizontal
import jets
import numpy as np
import recover
import tail
from assemble import spaces
from elastic import basis
from material import EYE, INDEX, ROT, D, W, strain, tr
from measure import rel
from recover import S, local
from tangent import GRAD, H


def source(g, v, order):
    axes = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = axes[:, None] + H * D[:, None, None] * rate[:, None]
    span = EYE[1] - axes[:, :, 2] * axes[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    frame = np.stack([span, np.cross(axes[:, :, 2], span), axes[:, :, 2]], axis=-1)[:, None] @ ROT
    t = GRAD @ (np.linalg.inv(jac) @ frame)
    dv = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * H * W), float)

    def law(a):
        return ((strain(a) @ jets.LAW) * dv[..., None])[..., INDEX]

    a = tr(v[:, None, :, :, 0]) @ t
    s1 = law(tr(frame) @ a)
    dx, dy = v[:, 3:6].sum(axis=1), v[:, 6:].sum(axis=1)
    ref = axes + H * rate
    top = np.cross(dx[:, :, order - 2], ref[:, :, 1]) + np.cross(ref[:, :, 0], dy[:, :, order - 2])
    if order == 2:
        p = frame @ law(tr(a) @ a / 2) + a @ s1
    else:
        b = tr(v[:, None, :, :, 1]) @ t
        p = frame @ law(tr(a) @ b) + a @ law(tr(frame) @ b + tr(a) @ a / 2) + b @ s1
        top += np.cross(dx[:, :, 0], dy[:, :, 0])
    out = (t @ tr(p)).sum(axis=1)
    out[:, :3] += 10 * g.area[:, None, None] * top[:, None, :]
    return out


def assemble(job):
    row, states = job
    coords, _ = horizontal.kernels(16)
    transform = np.column_stack(spaces(tail.COMMON, "tail", row, 0))
    u = transform @ np.vstack([states[local(row)], states[:S]]).reshape(1110, -1)
    f = np.zeros((1595, 3))
    pos = 0
    for p in range(5):
        with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
            keys, q = src["keys"], src["q"]
        sl = slice(pos, pos + q.shape[1])
        pos = sl.stop
        for cell in range(16):
            g, x, y, dx, dy, _ = coords(row, p, cell)
            phi = basis(keys, q, cell, x, y, du=dx, dv=dy, g=g)
            field = (phi @ u[sl]).reshape(len(x), 9, 3, -1)
            out = source(g, field, 1 + states.shape[1])
            f[sl] += phi.reshape(-1, q.shape[1]).T @ out.reshape(-1, 3)
    return (transform.T @ f).ravel()


def predict(pool, u, rhs):
    states = u[:, None]
    factors = recover.factor()
    errors = [rel(recover.action(u), rhs)]
    for _ in range(2):
        f = np.zeros_like(u)
        for row, block in enumerate(pool.map(assemble, [(i, states) for i in range(7)])):
            f[local(row)] = block[: recover.INSIDE]
            f[:S] += block[recover.INSIDE :]
        v = recover.solve(*factors, -f)
        errors.append(rel(recover.action(v), -f))
        states = np.column_stack([states, v])
    return states, errors
