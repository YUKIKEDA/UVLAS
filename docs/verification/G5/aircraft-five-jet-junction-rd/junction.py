"""Build the boundary stiffness and both sides of the depth-moment coupling."""

import inspect
import os
import sys
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import mapped
import mesh
import mixed
import numpy as np
import root
import upper
from cardinal_basis import cardinal
from geometry import NODES, SCALE, B
from layers import PARTS, TABLE
from web_action import NU, E
from web_transfer import displacement

OUT = Path(os.environ["JET_JUNCTION"])
MU = E / (2 * (1 + NU))
LAM = 2 * MU * NU / (1 - 2 * NU)


def columns(x, y, *, arm=False):
    # Retrieve the basis already used by the transposed-force closure.
    _, back = displacement(x, y, np.zeros((12576 + 16 * 1595, 3)), arm=arm)
    ((idx, ids, phi, dofs, dx),) = inspect.getclosurevars(back).nonlocals["blocks"]
    assert np.array_equal(idx, np.arange(len(x)))
    return ids, phi, np.arange(dofs.start, dofs.stop), dx.transpose(1, 2, 3, 0)


def fields(m, x, w):
    a, b = m.horizontal(x, w)
    ids, phi, top, dx = columns(a, b)
    active = np.any(phi[:, 1:] != 0, axis=(0, 1))
    ids = ids[active]
    phi = phi[:, 1:, active]
    side = np.empty(0, int)
    front = m.mid and m.part < 2
    if front:
        _, _, side, arm = columns(0.1 + B * b + (2 * m.part - 1) * 0.002 * SCALE, b, arm=True)
        base = upper.offset(m, a, b, w * 0)[:, 1:]
        slope = upper.offset(m, a, b, w * 0 + 1)[:, 1:] - base
        offset = np.stack([base, slope], axis=1)
    both = np.union1d(top, side)
    t = np.zeros((len(x), 2, 3, 3, len(both)))
    t[:, 0, :2][:, :, :, np.searchsorted(both, top)] = dx[:, 1:]
    if front:
        t[:, :, :, :, np.searchsorted(both, side)] += np.einsum("ndij,njak->ndiak", offset, arm)
    return ids, phi, both, t


def products(m, i, data):
    x, w, area = data
    ids, g, beam, b = fields(m, x, w)
    blocks = mixed.integrate(m, i, x, w)
    inner = np.concatenate([q for q, _ in blocks])
    moments = np.concatenate([h for _, h in blocks], axis=3)
    assert len(inner) == len(np.unique(inner))
    # Weight the tensor stress of the beam once for all adjoints.
    stress = MU * (b + b.swapaxes(2, 3))
    trace = np.trace(b, axis1=2, axis2=3)
    stress += LAM * np.eye(3)[:, :, None] * trace[:, :, None, None, :]
    stress *= area[:, None, None, None, None]
    edge = np.einsum("ij,njklm->niklm", mixed.MASS, stress)
    width = len(beam)
    bb = b.reshape(-1, width).T @ edge.reshape(-1, width)
    bi = moments.reshape(-1, len(inner)).T @ stress.reshape(-1, 3 * width)
    bx = g.reshape(-1, len(ids)).T @ edge[:, 0, :2].reshape(-1, 3 * width)
    lhs = g.transpose(1, 2, 0).copy() * area
    gg = (lhs[:, None] @ g.transpose(1, 0, 2)) * mixed.D
    gi = lhs[:, None] @ moments[:, 0].transpose(1, 0, 2)
    return (ids, beam, inner), (bb, bi, bx, gg, gi)


def run(row):
    now = perf_counter()
    m, i = PARTS[row]
    groups = {}
    count = 0
    for piece in root.pieces(m, i, 16):
        key, value = products(m, i, piece)
        label = tuple(tuple(a) for a in key)
        if label in groups:
            for u, v in zip(groups[label], value, strict=True):
                u[...] += v
        else:
            groups[label] = value
        count += len(piece[0])
    size = 0
    for j, ((ids, beam, inner), (bb, bi, bx, gg, gi)) in enumerate(groups.items()):
        size += sum(x.nbytes for x in (bb, bi, bx, gg, gi))
        np.savez(
            OUT / f"{row}-{j}.npz",
            ids=ids,
            beam=beam,
            inner=inner,
            bb=bb,
            bi=bi,
            bx=bx,
            gg=gg,
            gi=gi,
        )
    print(row, count, len(groups), size, perf_counter() - now, flush=True)


if __name__ == "__main__":
    left, log = upper.pullback.element.interpolate(NODES)
    with (
        patch.object(upper, "LEFT", left[:, :12]),
        patch.object(upper, "LOG", log[:, :12]),
        patch.object(mesh, "basis", cardinal),
        patch.object(mapped, "numbering", lambda: TABLE),
    ):
        for s in sys.argv[3:]:
            run(int(s))
