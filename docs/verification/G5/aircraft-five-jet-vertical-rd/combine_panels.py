"""Reduce all panel forces and compare work to the complex energy derivative."""

import json

import join
import numpy as np
from measure import rel
from panels import OUT
from pressure import LOAD
from wing_blocks import DATA


def group(skin, indices):
    ext = np.zeros((12576 + 16 * 1595, 3, 6))
    inside = np.zeros((7476, 15))
    total = np.zeros(2)
    det = np.inf
    lines = points = 0
    for i in indices:
        with np.load(OUT / f"panel{i}.npz") as src:
            ext += src["external"]
            inside += src["inside"]
            total += src["total"]
            lines += int(src["lines"])
            points += int(src["count"])
            det = min(det, float(src["det"]))
    result = np.zeros((84051, 6))
    for k in range(6):
        skin.f = ext[:12576, :, k]
        skin.vol = ext[12576:, :, k].reshape(16, 1595, 3)
        result[:61623, k] = skin.reduce()
    result[61623:, :5] = inside.reshape(-1, 5)
    direct = np.load(LOAD / "solution.npz")["q"][:84051, 0] @ result[:, 0]
    return result, {
        "work_J": float(direct),
        "energy_J": float(total[0]),
        "work_error": float(abs(direct / total[1] - 1)),
        "min_det": det,
        "lines": lines,
        "points": points,
    }


def check(a):
    return {
        "force": rel(a[:, 0], a[:, 2]),
        "tangent": rel(a[:, 1], a[:, 3]),
        "omit_geometric": rel(a[:, 1] - a[:, 4], a[:, 3]),
        "omit_rotation": rel(a[:, 1] - a[:, 5], a[:, 3]),
    }


def run():
    with np.load(DATA) as data:
        skin = join.Skin(data)
    parts = {}
    report = {}
    for name, indices in [("web", range(17)), ("ribs", range(17, 44))]:
        a, r = group(skin, indices)
        r.update(check(a))
        r["internal"] = check(a[61623:])
        r["boundary"] = check(a[:61623])
        r["beam"] = check(a[:96])
        parts[name] = a
        report[name] = r
    assert sum(item["lines"] for item in report.values()) == 182560
    total = parts["web"] + parts["ribs"]
    report["both"] = check(total)
    for name, a in parts.items():
        report["both"][f"omit_{name}"] = [
            rel(total[:, j] - a[:, j], total[:, 2 + j]) for j in range(2)
        ]
    np.save(OUT / "combined.npy", total)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
