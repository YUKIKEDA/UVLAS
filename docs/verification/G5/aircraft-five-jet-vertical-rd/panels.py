"""Assemble nonlinear interior and boundary work on real vertical material lines."""

import os
import sys
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import interior
import mapped
import mesh
import numpy as np
import root
import upper
from cardinal_basis import cardinal
from domain import gauss
from geometry import SCALE, B
from junction import LAM, MU
from layers import PARTS, TABLE
from linear_observations import coefficients
from material import tr
from pressure import LOAD, H
from trace_field import boundary, interpolants
from wing_blocks import layout

OUT = Path(os.environ["JET_VERTICAL"])
EYE = np.eye(3)


def law(e):
    return 2 * MU * e + LAM * np.trace(e, axis1=1, axis2=2)[:, None, None] * EYE


def stress(v, wt):
    x, d, y, dy = [v[:, :, :, i] for i in range(4)]
    f = EYE + x
    det = float(np.min(np.linalg.det(f)))
    assert det > 0
    e = (x + tr(x) + x @ tr(x)) / 2
    de = d @ tr(f)
    s = law(e)
    ds = law((de + tr(de)) / 2)
    force = s @ f
    geo = s @ d
    tangent = geo + ds @ f
    full = EYE + y + 1j * H * dy
    ec = (full @ tr(full) - EYE) / 2
    sc = 2 * MU * (ec + np.trace(ec, axis1=1, axis2=2)[:, None, None] * (LAM / (2 * MU)) * EYE)
    oracle = sc @ full
    energy = np.sum((wt / 2) * np.sum(s * e, axis=(1, 2)))
    work = np.sum((wt / 2) * np.sum(sc * ec, axis=(1, 2)).imag) / H
    return (
        np.stack([force, tangent, oracle.real, oracle.imag / H, geo], axis=-1)
        * wt[:, None, None, None],
        np.array([energy, work]),
        det,
    )


def piece(m, i, coord, states, *, external, inside):
    x, w, area = coord
    data, coeff, z = states
    a, b = m.horizontal(x, w)
    top, reduce = boundary(a, b, data, coeff)
    front = m.mid and m.part < 2
    if front:
        endpoint = 0.1 + B * b + (2 * m.part - 1) * 0.002 * SCALE
        arm, edge = boundary(endpoint, b, data, coeff, arm=True)
        moment = np.zeros((*arm.shape[:3], 5))
    forces = np.zeros((*top.shape[:3], 5))
    with patch.object(interior, "gauss", lambda low, h, n: gauss(low, h, 21)):
        depths, wt = interior.interval(m, i, x, w)
    ids, ix = np.nonzero(wt.reshape(len(a), -1) > 0)
    vol = wt.reshape(len(a), -1)[ids, ix] * area[ids]
    depths = depths.reshape(len(a), -1)[ids, ix]
    total = np.zeros(2)
    smallest = np.inf
    for start in range(0, len(ids), 3072):
        sl = slice(start, start + 3072)
        j = ids[sl]
        d = depths[sl]
        values = np.zeros((len(j), 3, 3, 4))
        values[:, :2] = top[j, 1:]
        if front:
            off = upper.offset(m, a[j], b[j], d)[:, 1:]
            values += np.einsum("nij,njkl->nikl", off, arm[j])
        blocks = mapped.mapped(m, i, x[j], w[j], d)
        for k, phi in blocks:
            field = (phi[:, 1:] @ z[k]).reshape(len(j), 3, 3, 2)
            values[..., :2] += field
            values[..., 2:] += field
        f, energy, det = stress(values, vol[sl])
        total += energy
        smallest = min(smallest, det)
        np.add.at(forces[:, 1:], j, f[:, :2])
        if front:
            np.add.at(moment, j, np.einsum("nij,nikl->njkl", off, f))
        for k, phi in blocks:
            inside[k] += phi[:, 1:].reshape(-1, 224).T @ f.reshape(-1, 15)
    reduce(forces, external)
    if front:
        edge(moment, external)
    return total, smallest, len(ids), len(x)


def run(worker):
    u = np.load(LOAD / "solution.npz")["q"][:84051, [4, 0]]
    coeff = np.zeros((12576 + 16 * 1595, 6))
    coeff[:32] = u[:96].reshape(32, 6)
    for row in range(16):
        vol, grid, _ = coefficients(row, u)
        nodes, _ = layout(row)
        coeff[nodes] = grid[nodes]
        coeff[12576 + 1595 * row : 12576 + 1595 * (row + 1)] = vol
    states = interpolants(u), coeff.reshape(-1, 3, 2), u[61623:].reshape(-1, 6)
    for k in worker:
        start = perf_counter()
        m, i = PARTS[k]
        external = np.zeros((len(coeff), 3, 6))
        inside = np.zeros((7476, 15))
        total = np.zeros(2)
        smallest = np.inf
        count = lines = 0
        for c in root.pieces(m, i, 16):
            energy, det, n, r = piece(m, i, c, states, external=external, inside=inside)
            total += energy
            smallest = min(det, smallest)
            count += n
            lines += r
        np.savez(
            OUT / f"panel{k}.npz",
            external=external,
            inside=inside,
            total=total,
            det=smallest,
            count=count,
            lines=lines,
        )
        print(k, lines, count, total, smallest, perf_counter() - start, flush=True)


if __name__ == "__main__":
    with patch.object(mesh, "basis", cardinal), patch.object(mapped, "numbering", lambda: TABLE):
        run([int(k) for k in sys.argv[3:]])
