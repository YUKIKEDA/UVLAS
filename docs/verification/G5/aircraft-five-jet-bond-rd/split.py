"""Integrate each side of the root extension's clipped cubic separately."""

import json
import os
from copy import copy
from pathlib import Path
from unittest.mock import patch

import bonded
import cells
import coupled
import join
import numpy as np
from attachment import Beam
from blend import B0, SCALE, B, G
from geometry import NODES, face
from jet_shape import R

ORIGINAL = cells.regions
STATS = []


def divided(row, p, stations):
    assert row == 0
    for i, j, g in ORIGINAL(row, p, stations):
        n = cells.N
        t = g.t[::n]
        w = g.w.reshape(n, n)
        size = 2 * (w[:, -1] - w[:, 0]) / (cells.X[-1] - cells.X[0])
        low = w[:, 0] - size * (cells.X[0] + 1) / 2
        high = low + size
        target = 0.26 - 0.0004 * np.sqrt(G)
        y = 0.075 * t
        for _ in range(6):
            cut = (0.1 - target + (B - B0) * y) / SCALE
            point = face(0.075 * t, cut)[0]
            y = point[:, 1]
        residual = np.max(abs(point[:, 0] - B0 * y - target))
        assert residual <= 1e-15
        inside = (low < cut) & (cut < high)
        assert np.all(inside) or np.all(high < cut) or np.all(low > cut)
        if not inside[0]:
            yield i, j, g
            continue
        STATS.append(
            {
                "n": n,
                "panel": p,
                "i": i,
                "j": j,
                "sector": int(g.sector[1]),
                "low": float(min(cut - low)),
                "high": float(min(high - cut)),
                "line": residual,
            }
        )
        for left, right in ((low, cut), (cut, high)):
            part = copy(g)
            part.w = (left[:, None] + (right - left)[:, None] * (cells.X + 1) / 2).ravel()
            part.area = g.area * np.repeat((right - left) / size, n)
            yield i, j, part


def check_nodes():
    folder = Path(os.environ["BUILD"]) / "plate-inputs/five"
    model = json.loads((folder / "box.json").read_text())["model"]
    beams = sorted(model["beams"], key=lambda b: int(b["id"]))
    nodes = [x["nodes"][0] for x in beams] + [beams[-1]["nodes"][1]]
    origin = np.max(abs(np.array([x["origin"] for x in nodes]) - NODES[:, :3, 3]))
    rotation = np.max(abs(np.array([x["rotation"] for x in nodes]) - NODES[:, :3, :3]))
    return {"origin_m": origin, "rotation": rotation}


def run():
    out = bonded.OUT / "split"
    out.mkdir(exist_ok=True)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as src:
        skin = join.Skin(src)
        u = src["u"]
    skin.vol = skin.vol.astype(R)
    skin.f = skin.f.astype(R)
    beam = Beam()
    with (
        patch.object(cells, "projected", coupled.projected),
        patch.object(cells, "regions", divided),
        patch.object(bonded, "OUT", out),
    ):
        for n in (16, 18):
            bonded.strip(skin, beam, 0, n)
        root = bonded.report(u, [0])
    # Load the remaining strips from the unmodified experiment.
    for row in range(1, 16):
        for n in (16, 18):
            link = out / f"{row}-{n}.npz"
            if not link.exists():
                link.symlink_to("../" + link.name)
            assert link.samefile(bonded.OUT / link.name)
    with patch.object(bonded, "OUT", out):
        result = bonded.report(u, range(16))
    print(
        json.dumps(
            {"nodes": check_nodes(), "cuts": STATS, "root": root, "whole": result},
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    run()
