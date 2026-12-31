"""Evaluate each of seven tail strips, keeping the follower Jacobian unsymmetric."""

import os
from pathlib import Path
from time import perf_counter

import horizontal
import jets
import nodes
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from material import EYE, INDEX, PAIR, ROT, D, W, strain, tr
from recover import S, local
from reuse import SELECT

OUT = Path(os.environ["JET_NEWTON"])
ROOT = np.linalg.cholesky(jets.LAW).T
H = 0.0006
GRAD = np.zeros((len(D), 9, 3))
GRAD[:, 3:6, 0] = GRAD[:, 6:, 1] = np.column_stack([1 + 0 * D, D, D * D])
GRAD[:, 1, 2] = 1 / H
GRAD[:, 2, 2] = 2 * D / H


def fields(g, u, tangent):
    base = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = base[:, None] + H * D[:, None, None] * rate[:, None]
    span = EYE[1] - base[:, :, 2] * base[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    frame = np.stack([span, np.cross(base[:, :, 2], span), base[:, :, 2]], axis=-1)[:, None] @ ROT
    t = GRAD[:, SELECT, :] @ (np.linalg.inv(jac) @ frame)
    dv = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * H * W), float)
    delta = tr(u[:, None, SELECT, :]) @ t
    f = frame + delta
    det = float(np.min(np.linalg.det(f)))
    e = strain(tr(frame + delta / 2) @ delta)
    s = ((e @ jets.LAW) * dv[..., None])[..., INDEX]
    force = np.sum((t @ s) @ tr(f), axis=1)
    ref = base[:, :, :2] + H * rate[:, :, :2]
    pt = ref[:, :, 0] + u[:, 3:6].sum(axis=1)
    pw = ref[:, :, 1] + u[:, 6:].sum(axis=1)
    face = np.cross(pt, pw)
    orientation = float(np.min(np.sum(face * np.cross(ref[:, :, 0], ref[:, :, 1]), axis=1)))
    wt = 10 * np.asarray(g.area, float)
    external = -face * wt[:, None]
    if not tangent:
        return force, external, det, orientation, None, None
    n = len(u)
    b = np.empty((n, len(D), 6, 24))
    for j, (a, c) in enumerate(zip(*PAIR, strict=True)):
        v = t[..., a, None] * f[..., None, :, c]
        if a != c:
            v += t[..., c, None] * f[..., None, :, a]
        b[:, :, j] = v.reshape(n, -1, 24)
    weighted = ((ROOT @ b) * np.sqrt(dv)[:, :, None, None]).reshape(n, -1, 24)
    k = tr(weighted) @ weighted
    geometric = np.sum((t @ s) @ tr(t), axis=1)
    for j in range(3):
        k[:, j::3, j::3] += geometric
    pressure = np.stack([-nodes.skew(pw), nodes.skew(pt)], axis=1) * wt[:, None, None, None]
    return force, external, det, orientation, k, pressure


def strip(job):
    row, u, tangent = job
    start = perf_counter()
    coords, _ = horizontal.kernels(16)
    t = np.column_stack(spaces(tail.COMMON, "tail", row, 0))
    state = t @ np.r_[u[local(row)], u[:S]].reshape(-1, 3)
    out = np.zeros((1595, 6))
    acc = np.zeros((3, 3, 1110, 1110)) if tangent else None
    pos = 0
    det = orient = np.inf
    for p in range(5):
        with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
            keys, q = src["keys"], src["q"]
        size = q.shape[1]
        sl = slice(pos, pos + size)
        pos = sl.stop
        block = np.zeros((3, 3, size, size)) if tangent else None
        for cell in range(16):
            g, x, y, dx, dy, _ = coords(row, p, cell)
            psi = basis(keys, q, cell, x, y, du=dx, dv=dy, g=g)
            force, ext, d, o, k, c = fields(g, psi @ state[sl], tangent)
            det = min(det, d)
            orient = min(orient, o)
            phi = psi[:, SELECT].copy()
            left = phi.reshape(-1, size).T
            top = psi.reshape(len(x), 3, 3, -1).sum(axis=2)
            out[sl, :3] += left @ force.reshape(-1, 3)
            out[sl, 3:] += top[:, 0].T @ ext
            if tangent:
                for a in range(3):
                    for b in range(a, 3):
                        v = k[:, a::3, b::3].copy() @ phi
                        w = left @ v.reshape(-1, size)
                        block[a, b] += w
                        if b != a:
                            block[b, a] += w.T
                            z = (c[:, :, a, b, None] * top[:, 1:]).sum(axis=1)
                            follower = top[:, 0].T @ z
                            block[a, b] += follower
                            block[b, a] -= follower
        if tangent:
            for a in range(3):
                for b in range(3):
                    acc[a, b] += t[sl].T @ block[a, b] @ t[sl]
    if tangent:
        np.save(OUT / f"k{row}.npy", acc.transpose(2, 0, 3, 1).reshape(3330, 3330))
    return (
        (t.T @ out).reshape(-1, 2, 3).transpose(0, 2, 1).reshape(-1, 2),
        det,
        orient,
        perf_counter() - start,
    )
