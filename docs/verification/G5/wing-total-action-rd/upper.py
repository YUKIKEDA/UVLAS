"""Transport skin and section motions into a vertical panel, and return reactions."""

from functools import lru_cache
from types import SimpleNamespace
from unittest.mock import patch

import action
import blend
import cells
import direct
import mass
import mesh
import numpy as np
import pullback
from applied import table
from domain import RADIUS, REAR
from edge import invert
from geometry import SCALE, B, E, K, generators, initialize, mv, tr
from motion import closed
from points import STEPS

basis = lru_cache(maxsize=5)(table)
CHAIN = mass.frames(1)
LEFT, LOG = pullback.element.interpolate(CHAIN)


def transform(out):
    with np.load(out / "transform.npz") as data:
        active, keep = data["ids"], data["keep"]
    free = np.ones(16980, bool)
    free[active] = False
    free[mesh.MISSING] = False
    q = action.states()[:50940].reshape(16980, -1)
    q[active] = keep @ (keep.T @ q[active])
    q[mesh.MISSING] = 0
    q = q.reshape(-1, 4)

    def reduce(a):
        values = a.reshape(16980, -1)
        return np.vstack((values[free], keep.T @ values[active])).reshape(50691, -1)

    return np.column_stack([q[:, 3], q[:, :3].sum(axis=1)]), reduce


def shapes(work, g, key):
    row, p, i, j, col = key
    cuts, speed = cells.transverse(g.t, row)
    g.span = cuts[col + 1] - cuts[col]
    g.v = (g.w - cuts[col]) / g.span
    g.speed = speed[col] + g.v * (speed[col + 1] - speed[col])
    g.u = 2 * g.t - j // 2
    g.sector = (2 * row + j // 2, col)
    z, a = cells.auxiliary(g)
    pg, c = basis(work, row, p)
    _, b = cells.pg(g, p, i, j, c[4 * i + j])
    shape = np.concatenate([a, b], axis=2)[:, [0, 3, 6]]
    shape[:, 1:] = g.inv @ shape[:, 1:]
    return np.r_[z, pg], shape


def analytic(g, arm):
    row = g.row[0]
    twist = LOG[:, :, row : row + 1]
    pose = pullback.element.pose(LEFT[:, :, row : row + 1], twist, g.t)
    velocity = pullback.product(pose, twist[:, :, :, None])
    if arm:
        r = pose[:, :, 0, :, :3, :3]
        dr = velocity[:, :, 0, :, :3, :3]
        value = mv(r, g.arm)
        value[0, 0] += E[2]
        rate = (mv(dr, g.arm) + mv(r, g.at)) / g.pt[:, 1, None]
        f = np.stack([value, rate], axis=-2)
        return f[0, 0], f[1, :12], f[2]
    jet = tuple(np.broadcast_to(v, (*v.shape[:2], 16, *v.shape[3:])) for v in (pose, velocity))
    x, dx, d2 = (pullback.linearize if row else blend.modified)(g, jet)
    x[:, :, [0, 3, 6]] -= np.stack([g.p, g.pt, g.pw], axis=-1)

    def world(data):
        res = tr(data[..., [0, 3, 6]])
        res[..., 1:, :] = g.inv @ res[..., 1:, :]
        return res

    return world(x), world(dx), world(d2)


def paths(g, direction, arm):
    row = g.row[0]
    delta = np.zeros((1, 2, 6))
    delta.ravel()[-len(direction) :] = direction
    delta[:, :, :3] *= 0.075
    result = []
    with patch.object(direct, "DIRECTIONS", delta):
        for k in STEPS:
            v, w, p, r = (field[0, row] for field in direct.samples(CHAIN, g.t, k * 0.0005))
            spin = np.cross(w, g.arm) + g.at
            if arm:
                result.append(
                    np.stack([mv(r, g.arm) + E[2], mv(r, spin) / g.pt[:, 1, None]], axis=1)
                )
                continue
            data = np.stack(
                [p + mv(r, g.arm) - g.p, mv(r, v + spin) - g.pt, mv(r, g.aw) - g.pw], axis=1
            )
            if row == 0:
                a, b = blend.independent(g, SimpleNamespace(pull=np.eye(3)[None, None]))
                data[:, 1:] = (1 - a) * data[:, 1:] - tr(b)[:, :2] * data[:, :1]
                data[:, 0:1] *= 1 - a
            data[:, 1:] = g.inv @ data[:, 1:]
            result.append(data)
    return np.stack(result, axis=-1)


def surface(x, y, q, work, *, arm=False):
    s, a, v = invert(x, y)
    row = (v / 0.075).astype(int)
    t = v / 0.075 - row
    width = (0.1 + B * y - x) / SCALE
    c = 0.4 - v / 6
    p = (4 * a / c).astype(int)
    i = (4 * (4 * a - p * c) / (0.4 - row * 0.0125)).astype(int)
    j = (4 * t).astype(int)
    col = np.sum(width >= cells.transverse(t, row)[0], axis=0) - 1
    keys = np.column_stack([row] if arm else [row, p, i, j, col])
    states = np.zeros((len(x), 2 if arm else 3, 3, 2))
    ref = np.zeros((*states.shape[:-1], len(STEPS)))
    records = []
    for key in np.unique(keys, axis=0):
        idx = np.where(np.all(keys == key, axis=1))[0]
        r = key[0]
        g = initialize(row[idx], t[idx], width[idx])
        assert np.max(abs(g.p - s[idx])) < 1e-12
        g.station = np.arange(len(idx))
        base, _ = closed(g, np.zeros(3))
        inv = tr(base[:, :3, :3])
        spin = generators(np.zeros(3), 1)[r]
        if arm:
            g.arm = -inv[:, :, 2]
            g.at = -g.arm @ spin[:3, :3].T
            ids = phi = None
        else:
            g.arm = mv(inv, g.p - base[:, :3, 3])
            g.at = mv(inv, g.pt) - g.arm @ spin[:3, :3].T - spin[:3, 3]
            g.aw = mv(inv, g.pw)
            g.inv = np.linalg.inv(np.stack([g.pt[:, :2], g.pw[:, :2]], axis=1))
            ids, phi = shapes(work, g, key)
            raw = (phi @ q.reshape(-1, 6)[ids]).reshape(len(idx), 3, 3, 2)
            states[idx] = raw
            ref[idx] = raw[..., :1] + raw[..., 1:] * (0.0005 * np.array(STEPS))
        dofs = np.arange(max(0, (r - 1) * 6), (r + 1) * 6)
        u = q[dofs, 1]
        value, dx, d2 = analytic(g, arm)
        dx = dx[-len(u) :]
        states[idx, ..., 0] += value
        states[idx, ..., 1] += np.einsum("j,jnik->nik", u, dx)
        ref[idx] += paths(g, u, arm)
        records.append((idx, ids, phi, dofs, dx, d2))

    def scatter(loads, out):
        second = 0.0
        for idx, ids, phi, dofs, dx, d2 in records:
            load = loads[idx]
            if ids is not None:
                out.reshape(-1, 15)[ids] += phi.reshape(-1, len(ids)).T @ load.reshape(-1, 15)
            n = len(dofs)
            out[dofs] += dx.reshape(n, -1) @ load.reshape(-1, 5)
            h = pullback.polar(d2, load[..., 0])[-n:, -n:]
            geom = h @ q[dofs, 1]
            out[dofs, 1] += geom
            second += geom @ q[dofs, 1]
        return second

    return states, ref, scatter


def offset(m, x, y, d):
    _, a, v = invert(x, y)
    p = (0.4 - v / 6 - 2 * a) / 5
    depth = np.column_stack([p, 0.04 - K * p - a / 30, -np.ones_like(x)])
    out = np.zeros((len(x), 4, 2))
    scale = np.ones_like(x)
    if m.part == 1:
        high = 0.26 + REAR * y - RADIUS
        span = high - (0.1 + B * y + 0.002 * SCALE)
        scale = (high - x) / span
        out[:, 1, 0] = -d / span
        out[:, 2, 0] = d * (REAR + scale * (B - REAR)) / span
    out[:, 0, 0] = out[:, 2, 1] = scale * d
    out[:, 1:, 0] += scale[:, None] * depth
    return out
