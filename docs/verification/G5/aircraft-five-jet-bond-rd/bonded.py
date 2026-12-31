"""Assemble the skin force and the reaction on the spar at the reference geometry."""

import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import jets
import join
import numpy as np
from attachment import Beam, columns
from jet_shape import R, aux, pg

OUT = Path(os.environ["JET_BOND"])


def region(skin, g, cell, beam, stiff):
    row, p, i, j = cell
    shape, q, scale, _ = pg(g, row, p, i, j)
    card, ids, keep = aux(g, row)
    pos = max(0, 325 * p - 30)
    block = slice(pos, pos + q.shape[1])
    poly = ((q @ skin.coeff[row][block])[:, None, :] * scale[:, :, None]).reshape(-1, 9)
    nodes = np.where(keep[:, :, None], skin.nodes[ids], 0).astype(R).reshape(-1, 9)
    val, dt, dw = shape @ poly + card @ nodes
    active = slice(max(0, row - 1) * 2, (row + 1) * 2)
    delta = skin.nodes[active].ravel()
    field = np.column_stack([dt, dw, val[:, 3:]]) + np.einsum("k,knj->nj", delta, beam)
    load = (stiff @ field[:, :, None])[:, :, 0]
    skin.f[active] += (beam.reshape(len(delta), -1) @ load.ravel()).reshape(-1, 3)
    adj = np.stack(
        [np.column_stack([np.zeros((len(g.t), 3)), load[:, 18:]]), load[:, :9], load[:, 9:18]]
    )
    raw = (shape.swapaxes(1, 2) @ adj).sum(axis=0).reshape(-1, 3, 3)
    skin.vol[row, block] += q.T @ (raw * scale[:, :, None]).sum(axis=1)
    force = (card.swapaxes(1, 2) @ adj).sum(axis=0).reshape(-1, 3, 3)
    np.add.at(skin.f, ids[keep], force[keep])
    return np.sum(field * load)


def strip(skin, beam, row, n):
    skin.f.fill(0)
    skin.vol.fill(0)
    cells.N = n
    cells.X, cells.W = jets.leggauss(n)
    kernel = jets.compressed if n == 16 else jets.direct
    work = R(0)
    probes = []
    counts = 0
    stations = coupled.stations(row)
    series = beam.series(row, stations)
    for p in range(5):
        for i, j, g in cells.regions(row, p, stations):
            jets.rebuild(row, g, j)
            dx, err = columns(row, g, series)
            if err is not None:
                probes.append(err)
            stiff = np.concatenate([kernel(chunk) for chunk in jets.chunks(g)])
            work += region(skin, g, (row, p, i, j), dx, stiff)
            counts += len(g.t)
    assert work > 0 and probes
    np.savez(OUT / f"{row}-{n}.npz", load=skin.reduce(), work=work, probes=probes, count=counts)


def report(u, rows):
    orders = []
    forces = []
    energies = []
    for n in (16, 18):
        probes = []
        points = 0
        force = np.zeros_like(u, dtype=R)
        work = R(0)
        for row in rows:
            with np.load(OUT / f"{row}-{n}.npz") as data:
                probes.extend(data["probes"])
                points += int(data["count"])
                work += data["work"]
                force += data["load"]
        forces.append(force)
        energies.append(work / 2)
        orders.append(
            {
                "points": points,
                "probes": len(probes),
                "attachment": max(probes),
                "energy_J": float(work / 2),
                "work_error": float(abs(u @ force / work - 1)),
            }
        )
    a, b = forces

    def relative(x, y):
        return float(np.linalg.norm(x - y) / np.linalg.norm(y))

    error = {
        "beam": relative(a[:96], b[:96]),
        "skin": relative(a[96:], b[96:]),
        "total": relative(a, b),
        "energy": float(abs(energies[0] / energies[1] - 1)),
    }
    a[:96] = 0
    mutation = relative(a, b)
    passed = (
        max(error.values()) <= 1e-12
        and min(mutation, 1) > 1e-12
        and all(max(g["attachment"], g["work_error"]) <= 1e-12 for g in orders)
    )
    return {"orders": orders, "errors": error, "omitted": mutation, "passed": passed}


if __name__ == "__main__":
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as src:
        skin = join.Skin(src)
        u = src["u"]
    skin.vol = skin.vol.astype(R)
    skin.f = skin.f.astype(R)
    assert np.array_equal(skin.nodes[:32].ravel(), u[:96])
    mode = sys.argv[3]
    if mode == "whole":
        print(
            json.dumps(
                {"strips": [report(u, [i]) for i in range(16)], "whole": report(u, range(16))},
                indent=2,
                allow_nan=False,
            )
        )
    else:
        beam = Beam()
        rows = range(2) if mode == "pilot" else range(2 + int(mode), 16, 4)
        with patch.object(cells, "projected", coupled.projected):
            for row in rows:
                for n in (16, 18):
                    strip(skin, beam, row, n)
                print(json.dumps(report(u, [row]), allow_nan=False), flush=True)
