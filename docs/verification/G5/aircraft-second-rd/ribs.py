"""Verify the cut rib partition and clearance for the prescribed candidate."""

import json

import numpy as np
from domain import HALF, Member, quadrature, rib_limits
from mapped import WEB
from perf_inputs import divisions
from tensor import slots


def compute():
    grid = divisions(16, 6)
    assert grid["web"] == (WEB.count, 1)
    members = [WEB]
    for j, mid in enumerate((0.3, 0.6, 0.9), start=1):
        n, depth = grid[f"rib{j}"]
        assert depth == 1
        limits = rib_limits(mid + HALF * np.array([-1.0, 1.0]), mid)
        cuts = np.linspace(limits[0][0], limits[-1][0], n + 1)[1:-1]
        pieces = 0
        for part in range(3):
            left, right = limits[2 * part : 2 * part + 2]
            knots = (min(left), *(k for k in cuts if max(left) < k < min(right)), max(right))
            members.append(Member(mid, part, knots))
            pieces += len(knots) - 1
        assert pieces == n + 2
    entities = []
    total = 0
    weight = 0.0
    for m in members:
        ids = slots(m.count)
        assert ids.max() + 1 == 154 * m.count + 70
        total += 3 * int(ids.max() + 1)
        for i in range(m.count):
            s, t, _, _, _, dm = quadrature(m, i)
            assert len(set(4 * (s * 4).astype(int) + (t * 4).astype(int))) == 16
            assert min(dm) > 0
            weight += dm.sum()
        entities.append(m.count)
    assert abs(weight / 0.10494637345693472 - 1) < 1e-8
    return {"members": entities, "panels": sum(entities), "internal": total, "kg": weight}


if __name__ == "__main__":
    print(json.dumps(compute(), indent=2))
