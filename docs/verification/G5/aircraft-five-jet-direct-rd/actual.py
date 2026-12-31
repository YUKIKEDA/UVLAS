"""Direct extended-force evaluation at the fixed tail quadrature and geometry."""

import horizontal
import jets
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from material import EYE, INDEX, ROT, D, W, strain, tr
from recover import S, local
from tangent import GRAD, H

R = np.longdouble
assert np.finfo(R).nmant == 63


def actual(g, v):
    base = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = base[:, None] + H * D[:, None, None] * rate[:, None]
    span = EYE[1] - base[:, :, 2] * base[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    frame = np.stack([span, np.cross(base[:, :, 2], span), base[:, :, 2]], axis=-1)[:, None] @ ROT
    t = GRAD @ (np.linalg.inv(jac) @ frame)
    dv = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * H * W), float)
    delta = tr(v[:, None]) @ t
    f = frame + delta
    e = strain(tr(frame + delta / 2) @ delta)
    stress = ((e @ jets.LAW) * dv[..., None])[..., INDEX]
    internal = np.sum((t @ stress) @ tr(f), axis=1)
    det = np.sum(np.cross(f[..., 0], f[..., 1]) * f[..., 2], axis=-1)
    ref = base + H * rate
    x = ref[:, :, 0] + v[:, 3:6].sum(axis=1)
    y = ref[:, :, 1] + v[:, 6:].sum(axis=1)
    face = np.cross(x, y)
    direction = np.cross(ref[:, :, 0], ref[:, :, 1])
    orientation = np.sum(face * direction, axis=1)
    return internal, -10 * g.area[:, None] * face, float(det.min()), float(orientation.min())


def strip(job):
    row, u = job
    coords, _ = horizontal.kernels(16)
    t = np.column_stack(spaces(tail.COMMON, "tail", row, 0))
    state = t @ np.r_[u[local(row)], u[:S]].reshape(-1, 3).astype(R)
    out = np.zeros((1595, 6), dtype=R)
    pos = 0
    det = orient = np.inf
    for p in range(5):
        with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
            keys, q = src["keys"], src["q"]
        size = q.shape[1]
        sl = slice(pos, pos + size)
        pos = sl.stop
        for cell in range(16):
            g, x, y, dx, dy, _ = coords(row, p, cell)
            phi = basis(keys, q, cell, x, y, du=dx, dv=dy, g=g)
            force, ext, d, o = actual(g, phi @ state[sl])
            det = min(det, d)
            orient = min(orient, o)
            out[sl, :3] += phi.reshape(-1, size).T @ force.reshape(-1, 3)
            out[sl, 3:] += phi[:, :3].sum(axis=1).T @ ext
    return (t.T @ out).reshape(-1, 2, 3).transpose(0, 2, 1).reshape(-1, 2), det, orient
