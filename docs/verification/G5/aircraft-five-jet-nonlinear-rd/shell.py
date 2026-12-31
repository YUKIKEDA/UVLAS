"""Pull laminate forces and their derivatives back through the eccentric moving beam."""

import sys
from unittest.mock import patch

import blend
import cells
import coupled
import jets
import numpy as np
import pullback
import split
from jet_shape import aux, pg
from linear_observations import coefficients
from material import OUT, integrate
from pressure import LOAD, H, beams, frames
from wing_blocks import layout, mapping


def beam_data(g, row, inputs):
    init, current, complex_data, rot = inputs
    model = pullback.linearize if row else blend.modified
    old, _, _ = model(g, init)
    now, jac, second = model(g, current)
    check, jn, _ = model(g, complex_data)
    _, direction, _ = model(g, tuple(a[:, 12:13] for a in current))
    hess = (second[13:] - second[:12] - second[12]) / 2
    width = 12 if row else 6
    return (
        now - old,
        direction[0],
        check - old,
        jac[-width:].reshape(width, -1),
        hess[-width:].reshape(width, -1),
        (rot.T @ jn.reshape(12, -1))[-width:],
    )


def region(g, cell, inputs, u):
    row, p, i, j = cell
    coeff, grid, _ = u
    pos = max(0, 325 * p - 30)
    shape, t, scale, _ = pg(g, row, p, i, j)
    card, ids, keep = aux(g, row)
    q = t.astype(float)
    poly = q @ coeff[pos : pos + q.shape[1]].astype(float)
    w = scale.astype(float)
    raw = (poly[:, None, :] * w[:, :, None]).reshape(len(q), 18)
    nodes = np.where(keep[:, :, None], grid[ids], 0).reshape(-1, 18).astype(float)
    a = shape.astype(float)
    b = card.astype(float)
    delta = (
        (a @ raw + b @ nodes)
        .reshape(3, len(g.t), 3, 3, 2)
        .transpose(1, 3, 0, 2, 4)
        .reshape(len(g.t), 3, 9, 2)
    )
    x, d, probe, jac, hess, jn = beam_data(g, row, inputs)
    x += delta[..., 0]
    d += delta[..., 1]
    probe += delta[..., 0] + 1j * H * delta[..., 1]
    field, totals, det = integrate(g, (x, d, probe), 0.001)
    flat = field.reshape(-1, 5)
    forces = jac @ flat
    rotation = hess @ flat[:, 0]
    forces[:, 1] += rotation
    exact = jn @ (flat[:, 2] + 1j * H * flat[:, 3])
    forces[:, 2] = exact.real
    forces[:, 3] = exact.imag / H
    adj = field.reshape(len(g.t), 3, 3, 3, 5).transpose(2, 0, 3, 1, 4).reshape(3, len(g.t), 45)
    y = (a.swapaxes(1, 2) @ adj).sum(axis=0).reshape(len(q), 3, 15)
    vol = q.T @ np.sum(y * w[:, :, None], axis=1)
    force = (b.swapaxes(1, 2) @ adj).sum(axis=0).reshape(-1, 3, 15)
    return pos, vol, ids[keep], force[keep], np.column_stack([forces, rotation]), totals, det


def wing(row, state):
    coeff = coefficients(row, state)
    nodes, idx = layout(row)
    stations = coupled.stations(row)
    inputs = beams(frames(*state.T), row, stations)
    regions = split.divided if not row else cells.regions
    beam = np.zeros((12 if row else 6, 6))
    vol = np.zeros((1595, 15))
    f = np.zeros((12576, 15))
    total = np.zeros(2)
    smallest = np.inf
    count = 0
    for p in range(5):
        for i, j, g in regions(row, p, stations):
            jets.rebuild(row, g, j)
            pos, block, ids, v, r, energy, det = region(g, (row, p, i, j), inputs, coeff)
            vol[pos : pos + len(block)] += block
            np.add.at(f, ids, v)
            beam += r
            total += energy
            smallest = min(smallest, det)
            count += len(g.t)
    t = mapping(row)
    body = np.vstack([vol, f[nodes]])
    load = np.zeros((len(idx), 6))
    load[: -len(beam), :5] = np.vstack([t.T @ body[: len(t)], body[len(t) :]]).reshape(-1, 5)
    load[-len(beam) :] = beam
    np.savez(OUT / f"wing{row}.npz", idx=idx, load=load, total=total, count=count, det=smallest)
    print(row, total, smallest, flush=True)


if __name__ == "__main__":
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    state = np.load(LOAD / "solution.npz")["q"][:, [4, 0]]
    with patch.object(cells, "projected", coupled.projected):
        for s in sys.argv[3:]:
            wing(int(s), state)
