"""Evaluate error fields at the actual skin surfaces and middle surface."""

import json
import sys
from unittest.mock import patch

import blend
import cells
import coupled
import jets
import numpy as np
import pullback
import split
from attachment import Beam
from connected import END, beams
from jet_shape import R, aux, pg
from wing_blocks import DATA, OUT, layout, mapping


def states():
    with np.load(DATA) as src:
        u = src["u"]
    return np.column_stack([u, np.load(OUT / "solution.npy") - u[:, None]]).astype(R)


def trial(row, v):
    nodes, idx = layout(row)
    coeff = v[idx]
    count = 12 if row else 6
    tip = coeff[-count:]
    rest = coeff[:-count].reshape(-1, 3, 3)
    t = mapping(row)
    projected = t.astype(R) @ rest[: t.shape[1]].reshape(t.shape[1], 9)
    grid = np.zeros((12576, 9), dtype=R)
    grid[nodes] = np.vstack((projected[1595:], rest[t.shape[1] :].reshape(-1, 9)))
    return projected[:1595], grid, tip


def probe(row):
    coeff, grid, tip = trial(row, states())
    stations = coupled.stations(row)
    series = Beam().series(row, stations)
    regions = split.divided if row == 0 else cells.regions
    squared = np.zeros((4, 3, 3), dtype=R)
    count = 0
    for p in range(5):
        for i, j, g in regions(row, p, stations):
            jets.rebuild(row, g, j)
            count += len(g.t)
            shape, q, scale, _ = pg(g, row, p, i, j)
            card, ids, keep = aux(g, row)
            pos = max(0, 325 * p - 30)
            poly = (q @ coeff[pos : pos + q.shape[1]])[:, None, :] * scale[:, :, None]
            nodes = np.where(keep[:, :, None], grid[ids], 0)
            _, dx, _ = (pullback.linearize if row else blend.modified)(g, series)
            for z, d in enumerate((0, 0.5, 1)):
                powers = np.array([1, d, d * d])
                a = shape[0] @ np.einsum("imk,m->ik", poly, powers)
                b = card[0] @ np.einsum("imk,m->ik", nodes, powers)
                c = np.einsum("qnim,m,qk->nik", dx[-len(tip) :, :, :, :3], powers, tip).reshape(
                    -1, 9
                )
                for k, f in enumerate((a, b, c, a + b + c)):
                    squared[k, z] += np.sum(f.reshape(-1, 3) ** 2, axis=0)
    np.savez(OUT / f"error{row}.npz", squared=squared, count=count)


def energy(v):
    result = np.zeros(3, dtype=R)
    for row, k in enumerate(beams()):
        u = v[layout(row)[1]]
        a = np.load(OUT / f"wing{row}.npy", mmap_mode="r")
        for offset in range(0, len(u), 128):
            sl = slice(offset, offset + 128)
            result += np.sum(u[sl] * (a[sl].astype(R) @ u), axis=0)
        q = v[max(row - 1, 0) * 6 : (row + 1) * 6]
        result += np.sum(q * (k[-len(q) :, -len(q) :].astype(R) @ q), axis=0)
    assert np.all(result > 0)
    return np.sqrt(result[1:] / result[0])


def summary():
    total = 0
    count = 0
    for i in range(16):
        with np.load(OUT / f"error{i}.npz") as data:
            total += data["squared"]
            count += int(data["count"])
    assert count == 410624
    v = states()
    report = {"energy_norm": energy(v).astype(float).tolist()}
    for name, block in zip(
        ("beam", "pg", "auxiliary", "all"), (v[:96], v[96:END], v[END:], v), strict=True
    ):
        norms = np.linalg.norm(block, axis=0)
        report[name] = (norms[1:] / norms[0]).astype(float).tolist()
    for label, t in zip(("pg_field", "aux_field", "beam_field", "all_field"), total, strict=True):
        report[label] = np.sqrt(t[:, 1:] / total[-1, :, :1]).astype(float).tolist()
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    if sys.argv[3] == "summary":
        summary()
    else:
        with patch.object(cells, "projected", coupled.projected):
            for i in range(int(sys.argv[3]), 16, 4):
                probe(i)
