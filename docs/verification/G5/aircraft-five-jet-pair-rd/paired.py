"""Retain high and low words through both transformations and physical integration."""

import ctypes as ct
import os
from pathlib import Path

import horizontal
import jets
import numpy as np
import tail
from actual import R
from assemble import spaces
from elastic import basis
from material import EYE, ROT, D, W
from recover import INSIDE, S, local
from tangent import GRAD, H

OUT = Path(os.environ["JET_PAIR"])
lib = ct.CDLL(str(OUT / "kernel.so"))
ptr = np.ctypeslib.ndpointer(dtype=np.float64, flags=("C_CONTIGUOUS", "ALIGNED"))
lib.combine.argtypes = [ct.c_size_t, ct.c_bool, ptr, ptr, ptr]
lib.combine.restype = None
lib.project.argtypes = [ct.c_size_t] * 3 + [ptr] * 3
lib.project.restype = None
lib.integrate.argtypes = [ct.c_size_t] + [ptr] * 6
lib.integrate.restype = ct.c_double


def pair(x):
    x = np.asarray(x, dtype=R)
    hi = x.astype(float)
    return np.stack([hi, x - hi], axis=-1).astype(float)


def real(a):
    return a[..., 0].astype(R) + a[..., 1]


def add(a, b, multiply=False):
    a, b = map(np.ascontiguousarray, np.broadcast_arrays(a, b))
    assert a.shape[-1] == 2
    dst = np.empty_like(a)
    lib.combine(a.size // 2, multiply, a, b, dst)
    return dst


def project(m, x):
    m = np.ascontiguousarray(m)
    x = np.ascontiguousarray(x)
    rows, k = m.shape
    assert x.ndim == 3 and x.shape[0] == k and x.shape[-1] == 2
    dst = np.empty((rows, x.shape[1], 2))
    lib.project(rows, k, x.shape[1], m, x, dst)
    return dst


def physical(g, v):
    base = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = base[:, None] + H * D[:, None, None] * rate[:, None]
    span = EYE[1] - base[:, :, 2] * base[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    frame = np.stack([span, np.cross(base[:, :, 2], span), base[:, :, 2]], axis=-1)[:, None] @ ROT
    t = GRAD @ (np.linalg.inv(jac) @ frame)
    dv = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * H * W), float)
    n = len(g.area)
    assert v.shape == (n, 9, 3, 2) and frame.shape == (n, 56, 3, 3)
    assert t.shape == (n, 56, 9, 3) and dv.shape == (n, 56) and jets.LAW.shape == (6, 6)
    internal = np.empty_like(v)
    det = lib.integrate(n, *map(np.ascontiguousarray, (v, t, frame, dv, jets.LAW)), internal)
    ref = base + H * rate
    x = pair(ref[:, :, 0])
    y = pair(ref[:, :, 1])
    for k in range(3):
        x = add(x, v[:, 3 + k])
        y = add(y, v[:, 6 + k])
    i, j = [1, 2, 0], [2, 0, 1]
    face = add(add(x[:, i], y[:, j], True), -add(x[:, j], y[:, i], True))
    orientation = np.sum(real(face) * np.cross(ref[:, :, 0], ref[:, :, 1]), axis=1)
    assert np.isfinite(det) and np.isfinite(orientation).all()
    return internal, add(pair(-10 * g.area[:, None]), face, True), det, float(orientation.min())


def strip(job):
    row, u = job
    coords, _ = horizontal.kernels(16)
    t = np.column_stack(spaces(tail.COMMON, "tail", row, 0))
    state = project(t, np.r_[u[local(row)], u[:S]].reshape(-1, 3, 2))
    out = np.zeros((1595, 6, 2))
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
            m = phi.reshape(-1, size)
            force, ext, d, o = physical(g, project(m, state[sl]).reshape(-1, 9, 3, 2))
            det = min(det, d)
            orient = min(orient, o)
            out[sl, :3] = add(out[sl, :3], project(m.T, force.reshape(-1, 3, 2)))
            out[sl, 3:] = add(out[sl, 3:], project(phi[:, :3].sum(axis=1).T, ext))
    return (
        project(t.T, out).reshape(-1, 2, 3, 2).transpose(0, 2, 1, 3).reshape(-1, 2, 2),
        det,
        orient,
    )


def scatter(field, row, v):
    field[local(row)] = v[:INSIDE]
    field[:S] = add(field[:S], v[INSIDE:])


def residual(pool, u, g, step):
    field = np.zeros((len(u), 2, 2))
    det = area = np.inf
    for row, (v, d, o) in enumerate(pool.map(strip, [(i, u) for i in range(7)])):
        scatter(field, row, v)
        det = min(det, d)
        area = min(area, o)
    f = add(add(pair(g), field[:, 1]), pair(step), True)
    r = real(add(field[:, 0], -f))
    assert np.isfinite(r).all() and np.isfinite(f).all()
    return (
        r,
        real(f),
        {
            "det": det,
            "orientation": area,
            "residual": float(np.linalg.norm(r) / np.linalg.norm(real(f))),
        },
    )
