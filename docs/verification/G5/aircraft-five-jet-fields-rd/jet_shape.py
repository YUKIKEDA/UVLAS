"""Evaluate PG and auxiliary jets, their transposes, and complex-step probes."""

import cells
import join
import mesh
import numpy as np
from cardinal_basis import cardinal
from geometry import HALF, K, face

R = np.longdouble


def pg(g, row, p, i, j):
    keys, q = join.local(row, p)
    take = keys // 3072 == 4 * i + j
    terms = keys[take]
    mode = terms // 1024 % 3
    ix, iy = terms // 32 % 32, terms % 32
    scale = np.array([[1, 0, 0], [-0.5, 1, 0], [0.25, -1, 1]], dtype=R)[mode]
    t = g.t.astype(R)
    y = R(3) / 40 * (row + t)
    c = R(2) / 5 - y / 6
    a = g.p[:, 0] + HALF * g.n[:, 0] - K * y
    factor = R(640) / (32 - row)
    u = factor * (5 * a - p * c) - 2 * i - 1
    v = 8 * t - 2 * j - 1
    ut = factor * (5 * (g.pt[:, 0] + HALF * g.nt[:, 0] - R(3) * K / 40) + R(p) / 80)
    uw = factor * 5 * (g.pw[:, 0] + HALF * g.nw[:, 0])
    x = np.polynomial.polynomial.polyvander(u, max(ix))
    y = np.polynomial.polynomial.polyvander(v, max(iy))
    val = x[:, ix] * y[:, iy] / 1000
    dx = ix * x[:, np.maximum(ix - 1, 0)] * y[:, iy] / 1000
    dy = iy * y[:, np.maximum(iy - 1, 0)] * x[:, ix] / 1000
    dt = dx * ut[:, None] + 8 * dy
    dw = dx * uw[:, None]
    linear = mode == 1
    z = g.n[:, 2, None]
    for grad, dn in [(dt, g.nt), (dw, g.nw)]:
        grad[:, linear] = grad[:, linear] * z**3 + 3 * val[:, linear] * z**2 * dn[:, 2, None]
    val[:, linear] *= z**3
    return np.stack([val, dt, dw]), q[take].astype(R), scale, terms


def aux(g, row):
    r, col = g.sector
    ids = mesh.SKIN[4 * r : 4 * r + 5, 6 * col : 6 * col + 7].reshape(-1, 3)
    keep = (ids >= 0) & ~np.isin(ids, mesh.MISSING)
    cuts, speed = cells.transverse(g.t.astype(R), row)
    width = cuts[col + 1] - cuts[col]
    rate = speed[col] + g.v * (speed[col + 1] - speed[col])
    a, da = cardinal(4, tuple(g.u))
    b, db = cardinal(6, tuple(g.v))
    val = a[:, :, None] * b[:, None, :]
    dw = a[:, :, None] * db[:, None, :] / width[:, None, None]
    dt = 2 * da[:, :, None] * b[:, None, :] - rate[:, None, None] * dw
    return np.stack([val, dt, dw]).reshape(3, len(a), 35) / 1000, ids, keep


def lagrange(z, n):
    return np.array(
        [np.prod([(n * z - k) / (i - k) for k in range(n + 1) if k != i]) for i in range(n + 1)]
    )


def probe(g, row, p, i, j, *, terms, poly, nodes, fields):
    mid = len(g.t) // 2
    col = g.sector[1]
    h = R("1e-30")

    def evaluate(t, w):
        y = (row + t) * 3 / 40
        xyz, n = face(y, w)[:2]
        a = xyz[:, 0] + HALF * n[:, 0] - K * y
        u = 640 * (5 * a - p * (R(2) / 5 - y / 6)) / (32 - row) - 2 * i - 1
        v = 8 * t - 2 * j - 1
        value = (u ** (terms // 32 % 32)) * (v ** (terms % 32))
        value[terms // 1024 % 3 == 1] *= n[0, 2] ** 3
        cuts, _ = cells.transverse(t, row)
        z = (w - cuts[col]) / (cuts[col + 1] - cuts[col])
        weights = np.kron(lagrange(2 * t - j // 2, 4), lagrange(z, 6))
        return np.stack([value @ poly, weights @ nodes]) / 1000

    t, w = (np.array([x[mid]], dtype=np.clongdouble) for x in (g.t, g.w))
    a = evaluate(t + 1j * h, w)
    b = evaluate(t, w + 1j * h)
    obs = fields[:, :, mid]
    ref = np.stack([a.real, a.imag / h, b.imag / h], axis=1)
    errors = []
    for x, y in [*zip(obs, ref, strict=True), (obs.sum(axis=0), ref.sum(axis=0))]:
        for ix in (slice(1), slice(1, None)):
            d = np.linalg.norm(x[ix] - y[ix])
            errors.append(float(d / np.linalg.norm(y[ix])) if d else 0.0)
    return errors


def apply(skin, g, row, p, i, *, j, stiff):
    shape, q, scale, terms = pg(g, row, p, i, j)
    card, ids, keep = aux(g, row)
    pos = max(0, 325 * p - 30)
    block = slice(pos, pos + q.shape[1])
    poly = ((q @ skin.coeff[row][block])[:, None, :] * scale[:, :, None]).reshape(-1, 9)
    nodes = np.where(keep[:, :, None], skin.nodes[ids], 0).astype(R).reshape(-1, 9)
    fields = np.stack([shape @ poly, card @ nodes])
    errors = probe(g, row, p, i, j, terms=terms, poly=poly, nodes=nodes, fields=fields)
    val, dt, dw = fields.sum(axis=0)
    jets = np.column_stack([dt, dw, val[:, 3:]])
    load = (stiff @ jets[:, :, None])[:, :, 0]
    work = np.sum(load * jets)
    adj = np.stack(
        [np.column_stack([np.zeros((len(g.t), 3)), load[:, 18:]]), load[:, :9], load[:, 9:18]]
    )
    raw = (shape.swapaxes(1, 2) @ adj).sum(axis=0).reshape(-1, 3, 3)
    skin.vol[row, block] += q.T @ (raw * scale[:, :, None]).sum(axis=1)
    force = (card.swapaxes(1, 2) @ adj).sum(axis=0).reshape(-1, 3, 3)
    np.add.at(skin.f, ids[keep], force[keep])
    return errors, work
