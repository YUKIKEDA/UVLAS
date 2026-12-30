"""Whole-member mass and weighted velocity sampling maps on the cut panels."""

import json

import numpy as np
from domain import members, quadrature
from tensor import modes, slots

REFERENCE = np.array(
    [0.06688096670813981, 0.01484846891626496, 0.01268846891626496, 0.01052846891626496]
)


def inspect(member, i):
    s, t, w, long, d, dm = quadrature(member, i)
    if not np.all(dm > 0) or len(np.unique(4 * np.floor(4 * s) + np.floor(4 * t))) != 16:
        raise ValueError("empty cell")
    a = modes(s, t, w) * (member.factor(long, w, d) * np.sqrt(dm))[:, None]
    singular = np.linalg.svd(a, compute_uv=False)
    return {"panel": i, "mass": dm.sum(), "points": len(dm), "ratio": singular[-1] / singular[0]}


def run():
    volume = np.zeros(4)
    reports = []
    n = 0
    ratios = []
    for member in members():
        dim = int(slots(member.count).max()) + 1
        data = [inspect(member, i) for i in range(member.count)]
        volume[round(member.mid / 0.3)] += sum(row["mass"] for row in data)
        reports.append({"station": member.mid, "part": member.part, "scalar": dim, "panels": data})
        ratios.extend(row["ratio"] for row in data)
        n += dim
    err = np.max(abs(volume / REFERENCE - 1))
    return {
        "reports": reports,
        "total_panels": len(ratios),
        "scalar": n,
        "geometry": volume.tolist(),
        "mass_error": err,
        "minimum": min(ratios),
        "passed": bool(err <= 1e-8 and len(ratios) == 39 and min(ratios) > 1e-12),
    }


if __name__ == "__main__":
    results = run()
    print(json.dumps(results, indent=2, allow_nan=False))
    raise SystemExit(not results["passed"])
