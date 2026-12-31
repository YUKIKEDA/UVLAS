"""Compute the reference vertical reactions by two isotropic stress laws."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import direct_field
import elastic
import join
import mapped
import mesh
import numpy as np
import pullback
import upper
from cardinal_basis import cardinal
from domain import quadrature
from edge import invert
from geometry import NODES, SCALE, B
from tensor import slots
from web_transfer import arm_value, displacement

OUT = Path(os.environ["JET_WEB"])
E, NU = elastic.RIB["young"], elastic.RIB["poisson"]
PAIR = np.array([0, 1, 2, 1, 0, 0]), np.array([0, 1, 2, 2, 2, 1])


def stress(grad, dm):
    strain = (grad + grad.swapaxes(1, 2)) / 2
    mu = E / (2 * (1 + NU))
    lam = 2 * mu * NU / (1 - 2 * NU)
    a = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    s = np.diag([1, 1, 1, 2 * (1 + NU), 2 * (1 + NU), 2 * (1 + NU)])
    s[:3, :3] = (1 + NU) * np.eye(3) - NU
    engineering = strain[:, PAIR[0], PAIR[1]] * np.array([1, 1, 1, 2, 2, 2])
    sigma = engineering @ np.linalg.inv(s / E)
    b = np.empty_like(a)
    b[:, PAIR[0], PAIR[1]] = b[:, PAIR[1], PAIR[0]] = sigma
    w = dm / 2700
    work = np.array([w @ np.sum(strain * a, axis=(1, 2)), w @ np.sum(engineering * sigma, axis=1)])
    return np.stack([a, b], axis=-1) * w[:, None, None, None], work


def rel(a, b):
    diff = np.linalg.norm(a - b)
    return float(diff / np.linalg.norm(b)) if diff else 0.0


def panel(m, i, q, z, *, external, internal):
    grid = quadrature(m, i)
    xy, idx = np.unique(
        np.column_stack(m.horizontal(grid[3], grid[2])), axis=0, return_inverse=True
    )
    x, y = xy.T
    top, scatter = displacement(x, y, q)
    load = np.zeros((*top.shape, 2))
    front = m.mid and m.part < 2
    if front:
        xb = 0.1 + B * y + (2 * m.part - 1) * 0.002 * SCALE
        arm, transfer = displacement(xb, y, q, arm=True)
        side = np.zeros((*arm.shape, 2))
    work = np.zeros(2)
    worst = np.zeros(2)
    probes = 0
    for start in range(0, len(idx), 2048):
        sl = slice(start, start + 2048)
        _, _, w, long, d, dm = grid[:, sl]
        ix = idx[sl]
        basis = mapped.mapped(m, i, long, w, d)
        field = sum(phi @ z[ids] for ids, phi in basis)
        mid = slice(len(ix) // 2, len(ix) // 2 + 1)
        xyz = invert(x[ix[mid]], y[ix[mid]])[0]
        xyz[:, 2] -= d[mid]
        ref = direct_field.reference(m, i, xyz, z)
        worst[0] = max(worst[0], rel(field[mid, 1:], ref[:, 1:]))
        probes += 1
        field[:, :3] += top[ix]
        if front:
            shape = upper.offset(m, x[ix], y[ix], d)
            delta = shape @ arm[ix]
            field += delta
            worst[1] = max(worst[1], rel(delta[mid, 1:], arm_value(m, xyz, arm[ix[mid]])))
        f, value = stress(field[:, 1:], dm)
        work += value
        for ids, phi in basis:
            internal[ids] += (phi[:, 1:].reshape(-1, 224).T @ f.reshape(-1, 6)).reshape(-1, 3, 2)
        np.add.at(load[:, 1:], ix, f[:, :2])
        if front:
            np.add.at(side, ix, np.einsum("nij,nikl->njkl", shape[:, 1:], f))
    scatter(load, external)
    if front:
        transfer(side, external)
    return work, worst, probes, len(idx)


def main(mode):
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as data:
        skin = join.Skin(data)
        u = data["u"]
    q = np.vstack([skin.nodes, *skin.coeff])
    table = {}
    count = 0
    for m in join.members():
        table[m] = count + slots(m.count)
        count = table[m].max() + 1
    assert count == 7476
    z = 1e-4 * np.cos(np.arange(1, 22429).reshape(-1, 3))
    external = np.zeros((*q.shape, 2))
    internal = np.zeros((*z.shape, 2))
    work = np.zeros(2)
    worst = np.zeros(2)
    tests = points = 0
    panels = [(m, i) for m in table for i in range(m.count)]
    which = [0, 19] if mode == "pilot" else range(int(mode), 44, 4)
    left, log = pullback.element.interpolate(NODES)
    with (
        patch.object(upper, "LEFT", left[:, :12]),
        patch.object(upper, "LOG", log[:, :12]),
        patch.object(mesh, "basis", cardinal),
        patch.object(mapped, "numbering", lambda: table),
        patch.object(direct_field, "numbering", lambda: table),
    ):
        for key in which:
            w, e, n, total = panel(*panels[key], q, z, external=external, internal=internal)
            work += w
            worst = np.maximum(worst, e)
            tests += n
            points += total
    f = []
    for r in range(2):
        skin.f = external[:12576, :, r]
        skin.vol = external[12576:, :, r].reshape(16, 1595, 3)
        f.append(np.r_[skin.reduce(), internal[:, :, r].ravel()])
    np.savez(
        OUT / f"{mode}.npz",
        work=work,
        errors=worst,
        tests=tests,
        points=points,
        u=np.r_[u, z.ravel()],
        loads=np.array(f),
        panels=list(which),
    )


if __name__ == "__main__":
    main(sys.argv[3])
