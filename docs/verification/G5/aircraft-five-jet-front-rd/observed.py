"""Recover the coupled skin, web, rib, beam and tail displacements."""

import json
import sys
from unittest.mock import patch

import cells
import check_axis
import coupled
import field_error
import jets
import junction
import mapped
import mesh
import numpy as np
import upper
from cardinal_basis import cardinal
from domain import D
from geometry import NODES, SCALE, B
from layers import PARTS, TABLE
from measure import rel
from web_transfer import displacement
from wing_blocks import DATA, layout

from structure import OUT


def raw(v):
    data = np.zeros((12576 + 16 * 1595, 9))
    data[:32] = v[:96].reshape(32, 9)
    for row in range(16):
        coefficients, grid, _ = field_error.trial(row, v)
        nodes, _ = layout(row)
        data[nodes] = grid[nodes]
        data[12576 + 1595 * row : 12576 + 1595 * (row + 1)] = coefficients
    with np.load(DATA) as saved:
        assert (
            np.linalg.norm(data[:12576, ::3] - saved["nodes"]) / np.linalg.norm(saved["nodes"])
            <= 1e-12
        )
    return data.reshape(-1, 3, 3)


def vertical(v, job):
    q = raw(v)
    z = v[61623:].reshape(-1, 9)
    sums = np.zeros((2, 3, 3))
    counts = np.zeros(2, int)
    for m, i in PARTS[job::4]:
        slot = int(bool(m.mid))
        x, w, _ = check_axis.horizontal(m, i, 16)
        counts[slot] += len(x)
        for start in range(0, len(x), 600):
            sl = slice(start, start + 600)
            a, b = m.horizontal(x[sl], w[sl])
            top = np.stack([displacement(a, b, q[:, :, r])[0][:, 0] for r in range(3)], axis=-1)
            front = m.mid and m.part < 2
            if front:
                endpoint = 0.1 + B * b + (2 * m.part - 1) * 0.002 * SCALE
                arm = np.stack(
                    [displacement(endpoint, b, q[:, :, r], arm=True)[0] for r in range(3)], axis=-1
                )
            for k, d in enumerate((0.0, D / 2, D)):
                dep = np.full_like(a, d)
                blocks = mapped.mapped(m, i, x[sl], w[sl], dep)
                value = top.reshape(-1, 9) + sum(phi[:, 0] @ z[ids] for ids, phi in blocks)
                if front:
                    offset = upper.offset(m, a, b, dep)[:, 0]
                    value += np.einsum("ni,nijk->njk", offset, arm).reshape(-1, 9)
                sums[slot, k] += np.sum(value.reshape(-1, 3) ** 2, axis=0)
    np.savez(OUT / f"vertical{job}.npz", counts=counts, sums=sums)


def states():
    with np.load(junction.OUT / "wing.npz") as src:
        u = src["state"]
    return np.column_stack([u, np.load(OUT / "solution.npy") - u[:, None]])


def assess():
    with np.load(junction.OUT / "wing.npz") as main, np.load(OUT / "tail.npz") as t:
        u = np.r_[main["state"], t["u"]]
        x = np.vstack([np.load(OUT / "solution.npy"), t["x"]])
        rhs = np.vstack([main["rhs"], t["load"]])
        action = np.vstack([np.load(OUT / "force.npy"), t["force"]])
        report = {"tail_field": t["field"].tolist()}
    assert x.shape == (98937, 2)
    for name, sl in (
        ("tail", slice(84051, None)),
        ("all", slice(None)),
        ("vertical", slice(61623, 84051)),
        ("translation", np.arange(96).reshape(-1, 6)[:, :3].ravel()),
        ("rotation", np.arange(96).reshape(-1, 6)[:, 3:].ravel()),
    ):
        result = {"displacement": [rel(x[sl, j], u[sl]) for j in (0, 1)]}
        if name in ("all", "tail"):
            result["load"] = [rel(action[sl, j], rhs[sl, j]) for j in (0, 1)]
        report[name] = result
    total = 0
    count = 0
    for i in range(16):
        with np.load(OUT / f"error{i}.npz") as data:
            total += data["squared"]
            count += int(data["count"])
    assert count == 410624
    report["main_field"] = np.sqrt(total[-1, :, 1:] / total[-1, :, :1]).astype(float).tolist()
    sums = np.zeros((2, 3, 3))
    counts = np.zeros(2, int)
    for job in range(4):
        with np.load(OUT / f"vertical{job}.npz") as data:
            sums += data["sums"]
            counts += data["counts"]
    report["points"] = counts.tolist()
    for name, s in zip(("web_field", "rib_field"), sums, strict=True):
        report[name] = np.sqrt(s[:, 1:] / s[:, :1]).tolist()
    print(json.dumps(report, indent=2, allow_nan=False))


def run(job):
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    if job == "summary":
        assess()
        return
    v = states()
    left, log = upper.pullback.element.interpolate(NODES)
    with (
        patch.object(upper, "LEFT", left[:, :12]),
        patch.object(upper, "LOG", log[:, :12]),
        patch.object(mesh, "basis", cardinal),
        patch.object(mapped, "numbering", lambda: TABLE),
    ):
        vertical(v, int(job))
    with (
        patch.object(cells, "projected", coupled.projected),
        patch.object(field_error, "OUT", OUT),
        patch.object(field_error, "states", lambda: v),
    ):
        for i in range(int(job), 16, 4):
            field_error.probe(i)


if __name__ == "__main__":
    run(sys.argv[3])
