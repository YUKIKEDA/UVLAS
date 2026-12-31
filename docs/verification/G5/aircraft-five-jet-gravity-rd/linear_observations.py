"""Observe the linear response at the upper surface integration points."""

import json
import sys
from unittest.mock import patch

import blend
import cells
import coupled
import horizontal
import jets
import numpy as np
import pullback
import split
import tail
from assemble import spaces
from attachment import Beam
from elastic import basis
from jet_shape import R, aux, pg
from surface_load import OUT
from wing_blocks import layout, mapping


def coefficients(row, state):
    nodes, idx = layout(row)
    q = state[idx]
    beam = 12 if row else 6
    a = q[:-beam].reshape(-1, 3 * state.shape[1])
    t = mapping(row)
    core = t.astype(R) @ a[: t.shape[1]]
    grid = np.zeros((12576, a.shape[1]), dtype=R)
    grid[nodes] = np.vstack([core[1595:], a[t.shape[1] :]])
    return core[:1595], grid, q[-beam:]


def wing(row, state):
    coeff, grid, q = coefficients(row, state)
    stations = coupled.stations(row)
    series = Beam().series(row, stations)
    regions = split.divided if not row else cells.regions
    for p in range(5):
        for i, j, g in regions(row, p, stations):
            jets.rebuild(row, g, j)
            shape, t, scale, _ = pg(g, row, p, i, j)
            card, ids, keep = aux(g, row)
            _, dx, _ = (pullback.linearize if row else blend.modified)(g, series)
            raw = dx[-len(q) :, :, :, :3].sum(axis=-1)
            beam = np.einsum("kij,km->ijm", raw, q)
            start = max(0, 325 * p - 30)
            poly = (t @ coeff[start : start + t.shape[1]]) * scale.sum(axis=1)[:, None]
            nodes = np.where(keep[:, :, None], grid[ids], 0).sum(axis=1)
            y = shape[0] @ poly + card[0] @ nodes
            yield beam + y.reshape(beam.shape)


def aft(state):
    coords, _ = horizontal.kernels(16)
    u = state[84051:].reshape(4962, -1)
    for row in range(7):
        core, bound = spaces(tail.COMMON, "tail", row, 0)
        vol = core @ u[tail.inside(row)] + bound @ u[:468]
        start = 0
        for p in range(5):
            with np.load(tail.STRIP / f"tail-{row * 5 + p}.npz") as src:
                keys, q = src["keys"], src["q"]
            block = slice(start, start + q.shape[1])
            start = block.stop
            for cell in range(16):
                g, x, y, dx, dy, _ = coords(row, p, cell)
                phi = basis(keys, q, cell, x, y, du=dx, dv=dy, g=g)
                yield (phi[:, :3].sum(axis=1) @ vol[block]).reshape(len(x), 3, -1)


def summarize(tag, count):
    low = high = peak = None
    squares = 0
    points = 0
    for i in range(count):
        with np.load(OUT / f"{tag}{i}.npz") as data:
            low = data["low"] if low is None else np.minimum(low, data["low"])
            high = data["high"] if high is None else np.maximum(high, data["high"])
            peak = data["peak"] if peak is None else np.maximum(peak, data["peak"])
            points += int(data["count"])
            squares += data["squares"]
    assert points == (410624 if tag == "main_obs" else 143360)
    return {
        "low_z_m": low.tolist(),
        "high_z_m": high.tolist(),
        "max_norm_m": peak.tolist(),
        "combination": np.sqrt(squares[5:] / squares[3:5]).tolist(),
    }


def run(worker):
    with np.load(OUT / "solution.npz") as src:
        q = src["q"]
    if worker == "summary":
        beam = q[:96].reshape(16, 6, 5)
        report = {
            "wing": summarize("main_obs", 16),
            "tail": summarize("aft_obs", 1),
            "beam_m": np.linalg.norm(beam[:, :3] * 0.075, axis=1).max(axis=0).tolist(),
            "beam_rad": np.linalg.norm(beam[:, 3:], axis=1).max(axis=0).tolist(),
        }
        print(json.dumps(report, indent=2, allow_nan=False))
        return
    u = np.column_stack([q, q[:, :1] + q[:, 1:3] - q[:, 3:5]])
    cells.N = 16
    cells.X, cells.W = jets.leggauss(16)
    main = worker != "tail"
    tag = "main_obs" if main else "aft_obs"
    with patch.object(cells, "projected", coupled.projected):
        for i in range(int(worker), 16, 3) if main else range(1):
            values = np.concatenate(list(wing(i, u) if main else aft(u))).astype(float)
            z = values[:, 2, :5]
            np.savez(
                OUT / f"{tag}{i}.npz",
                count=len(z),
                low=z.min(axis=0),
                high=z.max(axis=0),
                peak=np.linalg.norm(values[:, :, :5], axis=1).max(axis=0),
                squares=np.sum(values**2, axis=(0, 1)),
            )


if __name__ == "__main__":
    run(sys.argv[3])
