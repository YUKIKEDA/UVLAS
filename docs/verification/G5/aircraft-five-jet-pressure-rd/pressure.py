"""Follower and dead load actions in an exponential chart at the current beam frames."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import blend
import cells
import coupled
import element
import jets
import nodes
import numpy as np
import pullback
import split
from attachment import Beam
from geometry import NODES
from jet_shape import aux, pg
from linear_observations import coefficients
from scipy.spatial.transform import Rotation
from surface_load import OUT as LOAD
from wing_blocks import layout, mapping

OUT = Path(os.environ["JET_PRESSURE"])
H = 1e-25


def frames(u, d):
    chain = NODES.copy()
    q = u[:96].reshape(16, 6)
    chain[1:, :3, 3] += 0.075 * q[:, :3]
    chain[1:, :3, :3] = NODES[1:, :3, :3] @ Rotation.from_rotvec(q[:, 3:]).as_matrix()
    direction = np.zeros((17, 6))
    direction[1:] = d[:96].reshape(16, 6)
    direction[:, :3] *= 0.075
    check = chain.astype(complex)
    spin = nodes.skew(direction[:, 3:])
    check[:, :3, 3] += 1j * H * direction[:, :3]
    check[:, :3, :3] += 1j * H * (chain[:, :3, :3] @ spin)
    return chain, direction, check


def series(chain, row, stations, dirs):
    with patch.object(element, "DIRECTIONS", dirs):
        left, twist = element.interpolate(chain)
    log = twist[:, :, row : row + 1]
    pose = element.pose(left[:, :, row : row + 1], log, stations)
    return tuple(
        np.broadcast_to(x, (*x.shape[:2], 16, *x.shape[3:]))
        for x in (pose, pullback.product(pose, log[:, :, :, None]))
    )


def beams(data, row, stations):
    chain, d, check = data
    init = Beam().series(row, stations)
    v = d[row : row + 2]
    e = element.DIRECTIONS[:12]
    directions = np.concatenate([e, v[None], e + v])
    actual = series(chain, row, stations, directions)
    numerical = series(check, row, stations, e)
    transform = np.eye(12, dtype=complex)
    for i in range(2):
        ix = slice(6 * i + 3, 6 * i + 6)
        transform[ix, ix] -= 0.5j * H * nodes.skew(v[i, 3:])
    return init, actual, numerical, transform


def face_jet(x):
    return x.reshape(*x.shape[:-2], 3, 3, 3).sum(axis=-1).swapaxes(-1, -2)


def beam_jet(g, row, inputs):
    init, actual, numerical, transform = inputs
    method = pullback.linearize if row else blend.modified
    old, j0, _ = method(g, init)
    now, j1, second = method(g, actual)
    probe, jn, _ = method(g, numerical)
    # The existing routine returns the first 12 derivatives only.
    pose, velocity = actual
    _, direction, _ = method(g, (pose[:, 12:13], velocity[:, 12:13]))
    mixed = (second[13:] - second[:12] - second[12]) / 2
    js = jn[:, :, :, :3].sum(axis=-1)
    jd = transform.T @ js.reshape(12, -1)
    return (
        face_jet(old),
        face_jet(now),
        face_jet(direction[0]),
        face_jet(probe),
        j0[:, :, :, :3].sum(axis=-1),
        j1[:, :, :, :3].sum(axis=-1),
        mixed[:, :, :, :3].sum(axis=-1),
        jd.reshape(js.shape),
    )


def tractions(g, old, x, d, probe):
    def cross(y):
        return np.cross(y[:, 1], y[:, 2])

    w = g.area[:, None]
    base = cross(old)
    area = cross(x)
    assert np.all(np.sum(area * base, axis=1) > 0)
    change = np.cross(d[:, 1], x[:, 2]) + np.cross(x[:, 1], d[:, 2])
    force = -10 * w * area
    tangent = -10 * w * change
    exact = -10 * w * cross(probe)
    fixed = np.zeros_like(force)
    fixed[:, 2] = 10 * g.area * np.linalg.norm(base, axis=1)
    return np.stack(
        [-10 * w * base, force, tangent, exact.real, exact.imag / H, fixed], axis=2
    ), exact


def wing(row, u, d):
    state = np.column_stack([u, d])
    coeff, grid, _ = coefficients(row, state)
    nodes0, idx = layout(row)
    width = 12 if row else 6
    stations = coupled.stations(row)
    inputs = beams(frames(u, d), row, stations)
    regions = split.divided if not row else cells.regions
    stiff = np.zeros((width, 9))
    vol = np.zeros((1595, 18))
    nodal = np.zeros((12576, 3, 6))
    totals = np.zeros((3, 6))
    for p in range(5):
        for i, j, g in regions(row, p, stations):
            jets.rebuild(row, g, j)
            shape, t, scale, _ = pg(g, row, p, i, j)
            card, ids, keep = aux(g, row)
            pos = max(0, 325 * p - 30)
            base = shape.transpose(1, 0, 2).astype(float)
            mode = scale.sum(axis=1).astype(float)
            q = t.astype(float)
            poly = (q @ coeff[pos : pos + len(q.T)].astype(float)) * mode[:, None]
            values = np.where(keep[:, :, None], grid[ids], 0).sum(axis=1).astype(float)
            eta = (base @ poly + card.transpose(1, 0, 2).astype(float) @ values).reshape(
                len(g.t), 3, 3, 2
            )
            old, x, dx, probe, j0, j1, h, jn = beam_jet(g, row, inputs)
            x += eta[:, :, :, 0]
            dx += eta[:, :, :, 1]
            probe += eta[:, :, :, 0] + 1j * H * eta[:, :, :, 1]
            loads, exact = tractions(g, old, x, dx, probe)
            totals += loads.sum(axis=0)
            f = loads.reshape(-1, 6)
            raw = base[:, 0].T @ loads.reshape(len(g.t), 18)
            vol[pos : pos + q.shape[1]] += q.T @ (raw * mode[:, None])
            force = (card[0].astype(float).T @ loads.reshape(len(g.t), 18)).reshape(-1, 3, 6)
            np.add.at(nodal, ids[keep], np.broadcast_to(force[:, None], (*keep.shape, 3, 6))[keep])

            def apply(b):
                return b[-width:].reshape(width, -1)

            stiff[:, 0] += apply(j0) @ f[:, 0]
            stiff[:, 1] += apply(j1) @ f[:, 1]
            stiff[:, 2] += apply(j1) @ f[:, 2] + apply(h) @ f[:, 1]
            projected = apply(jn) @ exact.ravel()
            stiff[:, 3] += projected.real
            stiff[:, 4] += projected.imag / H
            stiff[:, 5] += apply(j1) @ f[:, 5]
            stiff[:, 6] += apply(h) @ f[:, 1]
            stiff[:, 7] += apply(h) @ f[:, 5]
            stiff[:, 8] += apply(jn).imag @ f[:, 5] / H
    t = mapping(row)
    flat = np.vstack([vol, nodal[nodes0].reshape(-1, 18)])
    body = np.vstack([t.T @ flat[: len(t)], flat[len(t) :]]).reshape(-1, 6)
    out = np.zeros((len(idx), 9))
    out[:-width, :6] = body
    out[-width:] = stiff
    np.savez(OUT / f"wing{row}.npz", idx=idx, out=out, total=totals)


if __name__ == "__main__":
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    state = np.load(LOAD / "solution.npz")["q"]
    with patch.object(cells, "projected", coupled.projected):
        for s in sys.argv[3:]:
            wing(int(s), state[:, 4], state[:, 0])
