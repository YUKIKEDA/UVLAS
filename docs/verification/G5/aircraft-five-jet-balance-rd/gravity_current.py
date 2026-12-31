"""Update the beam entries of the gravitational generalized force."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import jets
import mesh
import numpy as np
import root
import split
import upper
from cardinal_basis import cardinal
from domain import D
from geometry import SCALE, B
from layers import PARTS
from pressure import LOAD, H, beams, frames
from shell import beam_data
from surface_load import ACC, forces
from trace_field import boundary, interpolants

OUT = Path(os.environ["JET_BALANCE"])


def skin(row, state):
    t = coupled.stations(row)
    inputs = beams(frames(*state.T), row, t)
    regions = split.divided if not row else cells.regions
    result = np.zeros((96, 4))
    dofs = slice(6 * max(0, row - 1), 6 * (row + 1))
    for p in range(5):
        for _, j, g in regions(row, p, t):
            jets.rebuild(row, g, j)
            *_, jac, hess, jn = beam_data(g, row, inputs)
            w = forces(g, 0.001)[:, :, 2, 0]

            def project(a, w=w):
                return a.reshape(len(a), len(w), 3, 9)[:, :, 2, :3].reshape(len(a), -1) @ w.ravel()

            oracle = project(jn)
            result[dofs] += np.column_stack(
                [project(jac), project(hess), oracle.real, oracle.imag / H]
            )
    return result


def vertical(pair, data, coeff):
    result = np.zeros((len(coeff), 3, 6))
    m, i = pair
    for x, w, area in root.pieces(m, i, 16):
        a, b = m.horizontal(x, w)
        _, reduce = boundary(a, b, data, coeff)
        f = np.zeros((len(x), 3, 3, 5))
        f[:, 0, 2, 0] = f[:, 0, 2, 2] = 2700 * ACC * D * area
        reduce(f, result)
        if m.mid and m.part < 2:
            endpoint = 0.1 + B * b + (2 * m.part - 1) * 0.002 * SCALE
            _, edge = boundary(endpoint, b, data, coeff, arm=True)
            offset = upper.offset(m, a, b, np.full_like(a, D / 2))[:, 0]
            edge(offset[:, :, None, None] * f[:, :1], result)
    return result[:32].reshape(96, 6)[:, :4]


def run(job):
    state = np.load(LOAD / "solution.npz")["q"][:, [4, 0]]
    data = interpolants(state)
    coeff = np.zeros((12576 + 16 * 1595, 3, 2))
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    with patch.object(mesh, "basis", cardinal), patch.object(cells, "projected", coupled.projected):
        a = sum(skin(i, state) for i in range(job, 16, 4))
        b = sum(vertical(pair, data, coeff) for pair in PARTS[job:17:4])
        c = sum(vertical(pair, data, coeff) for pair in PARTS[17 + job :: 4])
        np.savez(OUT / f"gravity{job}.npz", skin=a, web=b, ribs=c)


if __name__ == "__main__":
    run(int(sys.argv[3]))
