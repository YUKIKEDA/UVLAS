"""Accumulate the reduced linear skin response at two prescribed quadrature orders."""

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
from jet_shape import R, apply


def run(panels, n, src):
    skin = join.Skin(src)
    skin.f = skin.f.astype(R)
    skin.vol = skin.vol.astype(R)
    cells.N = n
    cells.X, cells.W = jets.leggauss(n)
    kernel = jets.compressed if n == 16 else jets.direct
    work = R(0)
    worst = np.zeros(6)
    count = 0
    with patch.object(cells, "projected", coupled.projected):
        for row, p in panels:
            for i, j, g in cells.regions(row, p, coupled.stations(row)):
                jets.rebuild(row, g, j)
                stiff = np.concatenate([kernel(chunk) for chunk in jets.chunks(g)])
                err, w = apply(skin, g, row, p, i, j=j, stiff=stiff)
                work += w
                worst = np.maximum(worst, err)
                count += len(g.t)
    assert count % n**2 == 0 and work > 0
    return {"errors": worst, "work": work, "count": count, "vol": skin.vol, "aux": skin.f}


def report(src, results):
    u = src["u"][96:]
    assert np.array_equal(u, np.concatenate([src["x"].ravel(), src["nodes"][src["free"]].ravel()]))
    skin = join.Skin(src)
    loads = []
    work = []
    summary = []
    for group in results:
        skin.vol = sum(g["vol"] for g in group)
        skin.f = sum(g["aux"] for g in group)
        f = skin.reduce()[96:]
        assert len(f) == 61527
        loads.append(f)
        w = sum(g["work"] for g in group)
        work.append(w)
        summary.append(
            {
                "energy_J": float(w / 2),
                "points": int(sum(g["count"] for g in group)),
                "errors": np.max([g["errors"] for g in group], axis=0).tolist(),
                "work_error": float(abs(u @ f / w - 1)),
            }
        )
    a, b = loads

    def rel(x):
        return float(np.linalg.norm(x - b) / np.linalg.norm(b))

    omitted = []
    for sl in (slice(8009 * 3), slice(8009 * 3, None)):
        mutation = a.copy()
        mutation[sl] = 0
        omitted.append(rel(mutation))
    energy = float(abs(work[0] / work[1] - 1))
    passed = (
        all(max(*s["errors"], s["work_error"]) <= 1e-12 for s in summary)
        and max(energy, rel(a)) <= 1e-12
        and min(omitted) > 1e-12
    )
    print(
        json.dumps(
            {
                "orders": summary,
                "load": rel(a),
                "energy": energy,
                "omitted": omitted,
                "passed": passed,
            },
            indent=2,
            allow_nan=False,
        )
    )
    assert passed


if __name__ == "__main__":
    output = Path(os.environ["JET_FIELDS"])
    orders = (16, 18)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as src:
        action = sys.argv[3]
        if action == "pilot":
            report(src, [[run([(1, 1)], n, src)] for n in orders])
        elif action == "whole":
            report(src, [[np.load(output / f"{n}-{k}.npz") for k in range(4)] for n in orders])
        else:
            k = int(action)
            panels = [(row, p) for row in range(k, 16, 4) for p in range(5)]
            for n in orders:
                np.savez(output / f"{n}-{k}.npz", **run(panels, n, src))
