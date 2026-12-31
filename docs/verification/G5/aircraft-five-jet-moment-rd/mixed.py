"""Integrate boundary-boundary and boundary-interior terms on skin-aligned cells."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import domain
import join
import mapped
import mesh
import numpy as np
import rib_cells
import subcells
import upper
from cardinal_basis import cardinal
from geometry import NODES, SCALE, B
from interior import OUT, Z, numbering, split
from lines import elastic
from moments import integrate
from web_transfer import displacement

D = domain.D
MASS = np.array([[D, D**2 / 2], [D**2 / 2, D**3 / 3]])


def pieces(m, i, n):
    def cuts(a, b, fs):
        items = subcells.cuts(a, b, fs)
        seam = split(m)
        if seam is not None and a < seam < b:
            items = sorted([*items, seam])
        return items

    with patch.object(rib_cells, "cuts", cuts):
        cells = rib_cells.rib(m, i, n) if m.mid else subcells.web(m, i, n)
        for ws, wt, lo, hi in cells:
            pos, dl = domain.gauss(lo[:, None], hi[:, None], n)
            w = np.repeat(ws, n)
            x = pos.ravel()
            subcells.validate(m, *m.horizontal(x, w))
            yield np.stack(
                [x, w, (dl * wt[:, None]).ravel() * (domain.HALF if m.mid else domain.RADIUS)]
            )


def stress(data):
    return elastic(data.reshape(-1, 3, 3)).reshape(data.shape)


def action(m, i, data, q, *, external, inner):
    x, w, area = data
    a, b = m.horizontal(x, w)
    top, back = displacement(a, b, q)
    t = np.zeros((len(x), 2, 3, 3))
    t[:, 0, :2] = top[:, 1:]
    front = m.mid and m.part < 2
    if front:
        arm, side = displacement(0.1 + B * b + (2 * m.part - 1) * 0.002 * SCALE, b, q, arm=True)
        base = upper.offset(m, a, b, w * 0)[:, 1:]
        slope = upper.offset(m, a, b, w * 0 + 1)[:, 1:] - base
        offset = np.stack([base, slope], axis=1)
        t += offset @ arm[:, None]
    blocks = integrate(m, i, x, w)
    moments = sum(phi @ Z[ids] for ids, phi in blocks)
    tau = stress(t) * area[:, None, None, None]
    edge = np.einsum("ij,njkl->nikl", MASS, tau)
    cross = stress(moments) * area[:, None, None, None]
    loads = np.stack([edge, cross], axis=-1)
    response = np.zeros((*top.shape, 2))
    response[:, 1:] = loads[:, 0, :2]
    back(response, external)
    if front:
        side(np.einsum("nijk,nijlm->nklm", offset, loads), external)
    for ids, phi in blocks:
        inner[ids] += phi.reshape(-1, 224).T @ tau.reshape(-1, 3)
    return np.array([np.sum(edge * t), np.sum(cross * t), np.sum(tau * moments)])


def run(n, ribs):
    table = numbering()
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as data:
        skin = join.Skin(data)
        u = data["u"]
    q = np.vstack([skin.nodes, *skin.coeff])
    external = np.zeros((*q.shape, 2))
    internal = np.zeros_like(Z)
    work = np.zeros(3)
    left, log = upper.pullback.element.interpolate(NODES)
    count = 0
    mass = 0.0
    with (
        patch.object(upper, "LEFT", left[:, :12]),
        patch.object(upper, "LOG", log[:, :12]),
        patch.object(mesh, "basis", cardinal),
        patch.object(mapped, "numbering", lambda: table),
    ):
        for m in table:
            if bool(m.mid) != ribs:
                continue
            for i in range(m.count):
                grid = np.concatenate(list(pieces(m, i, n)), axis=1)
                count += grid.shape[1]
                mass += 2700 * D * grid[2].sum()
                for start in range(0, grid.shape[1], 880):
                    work += action(
                        m, i, grid[:, start : start + 880], q, external=external, inner=internal
                    )
                print(m.mid, m.part, i, count, flush=True)
    f = []
    for j in range(2):
        skin.f = external[:12576, :, j]
        skin.vol = external[12576:, :, j].reshape(16, 1595, 3)
        f.append(skin.reduce())
    np.savez(
        OUT / f"mixed{n}-{ribs}.npz",
        work=work,
        count=count,
        mass=mass,
        external=np.stack(f),
        inner=internal.ravel(),
        u=u,
    )


if __name__ == "__main__":
    run(int(sys.argv[1]), bool(int(sys.argv[3])))
