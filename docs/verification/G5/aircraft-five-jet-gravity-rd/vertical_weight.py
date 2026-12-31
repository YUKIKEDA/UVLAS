"""Integrate gravity on the actual material lines of the web and ribs."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import join
import junction
import mapped
import mesh
import moments
import nodal
import numpy as np
import root
import upper
from capture import beam
from cardinal_basis import cardinal
from domain import D
from geometry import NODES, SCALE, B
from layers import PARTS, TABLE
from surface_load import ACC, OUT
from wing_blocks import DATA


def integral(m, i, long, w, d, *, factor, **kwargs):
    s, t = m.local(i, long, w, 0.0)
    return TABLE[m][i], moments.chart(s, t, w)[:, 1, 0] * factor[:, None] / D


def force(worker):
    total = 0.0
    points = 0
    external = np.zeros((12576 + 1595 * 16, 3))
    inside = np.zeros((7476, 3))
    for m, i in PARTS[worker::4]:
        for x, w, area in root.pieces(m, i, 16):
            a, b = m.horizontal(x, w)
            density = 2700 * ACC * area
            total += np.sum(density) * D
            points += len(a)
            ids, phi, top, dx = junction.columns(a, b)
            external[ids, 2] += phi[:, 0].T @ (density * D)
            external.ravel()[top] += dx[:, 0, 2].T @ (density * D)
            if m.mid and m.part < 2:
                endpoint = 0.1 + B * b + (2 * m.part - 1) * 0.002 * SCALE
                _, _, side, arm = junction.columns(endpoint, b, arm=True)
                offset = upper.offset(m, a, b, np.full_like(a, D / 2))[:, 0]
                external.ravel()[side] += np.einsum(
                    "ni,nij,n->j", offset, arm[:, :, 2], density * D
                )
            with patch.object(mapped, "fields", integral):
                for ids, weights in mapped.mapped(m, i, x, w, 0.0):
                    inside[ids, 2] += weights.T @ density
    np.savez(
        OUT / f"vertical{worker}.npz", external=external, inside=inside, total=total, count=points
    )


def combine():
    with np.load(DATA) as src:
        skin = join.Skin(src)
    total = 0
    points = 0
    external = inside = 0
    for i in range(4):
        with np.load(OUT / f"vertical{i}.npz") as src:
            external += src["external"]
            inside += src["inside"]
            total += float(src["total"])
            points += int(src["count"])
    assert points == 182560
    skin.f = external[:12576]
    skin.vol = external[12576:].reshape(16, 1595, 3)
    f = np.r_[skin.reduce(), inside.ravel()]
    ref, length, section, _ = beam(Path(os.environ["BUILD"]) / "plate-inputs/five")
    acceleration = np.zeros((17, 6))
    acceleration[:, 2] = ACC
    totals, ends, _ = nodal.evaluate(
        Path(os.environ["ASSEMBLY"]) / "nodal",
        ref,
        ref,
        length,
        section,
        v=np.zeros_like(acceleration),
        a=acceleration,
    )
    f[:96] += ends[:, 3]
    return f, total, totals[0] * ACC


if __name__ == "__main__":
    left, log = upper.pullback.element.interpolate(NODES)
    with (
        patch.object(upper, "LEFT", left[:, :12]),
        patch.object(upper, "LOG", log[:, :12]),
        patch.object(mesh, "basis", cardinal),
        patch.object(mapped, "numbering", lambda: TABLE),
    ):
        force(int(sys.argv[3]))
