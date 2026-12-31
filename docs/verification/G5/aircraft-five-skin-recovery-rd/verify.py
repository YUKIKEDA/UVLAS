"""Evaluate strips without QR compression and undo both triangular factors."""

import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import join
import mainwing
import numpy as np
import rear
import tail
from assemble import spaces
from factor import OUT
from modes import DST
from prepare import scatter
from scipy.linalg import solve_triangular


def rear_action(x):
    moment = np.zeros((3, 3))
    force = np.zeros_like(x)
    with patch.object(rear, "thin", lambda a: a):
        for i in range(7):
            core, bound = spaces(tail.COMMON, "tail", i, 0)
            q = core @ x[tail.inside(i)] + bound @ x[:468]
            f = np.zeros_like(q)
            start = 0
            for p in range(5):
                a = rear.panel(i, p)
                block = slice(start, start + a.shape[1])
                v = a @ q[block]
                moment += v.T @ v
                f[block] = a.T @ v
                start = block.stop
            assert start == 1595
            force[tail.inside(i)] = core.T @ f
            force[:468] += bound.T @ f
    return moment, force


def main_action(x):
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as file:
        skin = join.Skin(file)
    pg = x[:8009]
    nodes = np.zeros_like(skin.nodes)
    nodes[skin.free] = x[8009:]
    first = np.load(join.RETAIN / "first0.npy")
    nodes[skin.fixed] = first[1595:] @ pg[:1169]
    data = mainwing.contact()
    moment = np.zeros((3, 3))
    with (
        patch.object(cells, "projected", coupled.projected),
        patch.object(mainwing, "thin", lambda a: a),
    ):
        for i in range(16):
            ts = coupled.stations(i)
            q = scatter(pg, i, join.COMMON, join.WHOLE, join.RETAIN, order=0)
            start = 0
            for p in range(5):
                z, k, a = mainwing.panel(data, i, p, ts)
                block = slice(start, start + k)
                v = a @ np.vstack([q[block], nodes[z]])
                moment += v.T @ v
                f = a.T @ v
                skin.vol[i, block] = f[:k]
                skin.f[z] += f[k:]
                start = block.stop
            assert start == 1595
    return moment, skin.reduce()[96:].reshape(-1, 3)


def check(name):
    with np.load(DST / f"{name}-coordinates.npz") as data:
        x, y, common, root = [data[k] for k in ("x", "y", "common", "root")]
    target = y.T @ y
    measured, loads = (main_action if name == "main" else rear_action)(x)
    for i in range(16 if name == "main" else 7):
        with np.load(OUT / f"{name}{i}.npz") as p:
            ids, d, b = p["ids"], p["d"], p["b"]
        a = ids[: len(d)]
        s = ids[len(d) :]
        loads[a] = solve_triangular(d, loads[a], trans="T")
        loads[s] -= b.T @ loads[a]
    loads[common] = solve_triangular(root, loads[common], trans="T")
    work = y.T @ loads
    error = np.linalg.norm(loads - y, axis=0)
    limit = 1e-9 + 1e-5 * abs(target)
    ratio = max(np.max(abs(a - target) / limit) for a in (work, measured))
    delta = abs(work - measured).max()
    return {
        "target": target,
        "direct": measured,
        "assembled": work,
        "ratio": ratio,
        "delta": delta,
        "norm_error": error,
        "passed": bool(max(error) <= 1e-8 and delta <= 1e-8 and ratio <= 1),
    }


if __name__ == "__main__":
    print(json.dumps(check(sys.argv[1]), indent=2, allow_nan=False, default=lambda a: a.tolist()))
