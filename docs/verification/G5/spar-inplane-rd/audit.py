"""Check the auxiliary traces, field ordering and exact partition moments."""

import json
import sys
from pathlib import Path

import numpy as np
from geometry import initialize
from jets import kernel
from motion import prepare
from numpy.polynomial.legendre import leggauss
from split import COUNT, fields, grids, scalar
from trial import MASK
from trial import fields as previous
from variational import bound


def values(t, w, side, table):
    g = prepare(initialize(np.zeros(len(t), dtype=int), t, w))
    # Drop PG, which is independent of the trial basis under test.
    ids, v = scalar(g, side, (0, 3, 0), table)
    out = np.zeros((len(t), 3, COUNT - 324))
    out[:, :, ids[ids >= 324] - 324] = v[:, 0, :, ids >= 324].transpose(1, 2, 0)
    return out


def compare(table):
    t = np.linspace(0, 1, 17)
    edge = root = bond = 0.0
    for side in (-1, 1):
        w = np.full_like(t, side * 0.002)
        gap = values(t, w, side, table) - values(t, w, 0, table)
        edge = max(edge, float(np.max(abs(gap))))
        start = np.zeros_like(t)
        width = w + (bound(start, side)[0] - w) * t
        root = max(root, float(np.max(abs(values(start, width, side, table)))))
    for w in np.linspace(-0.002, 0.002, 17):
        x = values(t, np.full_like(t, w), 0, table)
        root = max(root, float(np.max(abs(x[0]))))
        bond = max(bond, float(np.max(abs(x[:, 0]))))
    indices = np.r_[
        152:476,
        np.concatenate([np.r_[38 * i : 38 * (i + 1), np.zeros(12, dtype=int)] for i in range(4)]),
    ]
    for i in range(4):
        indices[324 + 50 * i + 38 : 324 + 50 * (i + 1)] = np.array(
            [[476 + 2 * i + 8 * k, 477 + 2 * i + 8 * k] for k in range(6)]
        ).ravel()
    indices = indices[indices != MASK]
    jet = 0.0
    integral = np.zeros((3, 3))
    for cell, side, g in grids(12):
        old = np.zeros((len(g.t), 8, 524))
        idx, v = previous(g, side, cell, table)
        old[:, :, idx] = v
        idx, v = fields(g, side, cell, table)
        new = np.zeros((len(g.t), 8, COUNT))
        new[:, :, idx] = v
        jet = max(jet, float(np.max(abs(old[:, :, indices] - new[:, :, :523]))))
        for i, j in np.ndindex(3, 3):
            integral[i, j] += g.area @ (g.t**i * g.w**j)
    t, w = leggauss(32)
    t = (1 + t) / 2
    a, b = (bound(0.075 * t, side)[0] for side in (-1, 1))
    diff = 0.0
    for i, j in np.ndindex(3, 3):
        ref = w @ (t**i * (b ** (j + 1) - a ** (j + 1))) / (2 * (j + 1))
        diff = max(diff, float(abs(integral[i, j] / ref - 1)))
    return {"edge": edge, "root": root, "bond": bond, "jet": jet, "moment_relative": diff}


if __name__ == "__main__":
    errors = compare(kernel(Path(sys.argv[1]))[1])
    print(json.dumps(errors, indent=2, allow_nan=False))
    raise SystemExit(max(errors.values()) > 1e-10)
