"""Sum explicit admissible families only. Never extrapolate incomplete strips."""

import csv
import json
import sys
from pathlib import Path

import numpy as np
from domain import HALF, Member, rib_limits
from perf_inputs import divisions
from tensor import slots

# Original eleven-entry series at abd79b6f; numbering is historical.
SERIES = (*((s, c) for s in (16, 24, 32) for c in (4, 6, 8)), (48, 8), (64, 8))


def core(grid):
    nweb, depth = grid["web"]
    assert depth == 1
    web = Member(0.0, 0, tuple(np.linspace(0, 1.2, nweb + 1)))
    members = [web]
    for j, mid in enumerate((0.3, 0.6, 0.9), start=1):
        n, depth = grid[f"rib{j}"]
        assert depth == 1
        limits = rib_limits(mid + HALF * np.array([-1.0, 1.0]), mid)
        knots = np.linspace(limits[0][0], limits[-1][0], n + 1)[1:-1]
        total = 0
        for part in range(3):
            low, high = limits[2 * part : 2 * part + 2]
            points = (min(low), *(k for k in knots if max(low) < k < min(high)), max(high))
            m = Member(mid, part, points)
            members.append(m)
            total += m.count
        assert total == n + 2
    count = 0
    for m in members:
        count += 3 * int(slots(m.count).max() + 1)
        # The uncut center thickness line must visit all cells.
        w = np.zeros(4)
        low, high = m.bounds(w)
        for i, (a, b) in enumerate(zip(m.knots[:-1], m.knots[1:], strict=True)):
            knots = a + (b - a) * np.arange(5) / 4
            left = np.maximum(low, knots[:-1])
            right = np.minimum(high, knots[1:])
            assert np.all(right > left)
            s, t = m.local(i, (left + right) / 2, w, 0.0)
            z, _ = m.local(i, (left + right) / 2, w, 0.025)
            assert np.all((s > 0.75) & (s < 1) & (z > 0) & (z < 0.25))
            assert np.array_equal((4 * t).astype(int), np.arange(4))
    return count


def strips(root):
    data = {}
    for number in range(3, 7):
        with (root / f"{number}.csv").open() as f:
            for row in csv.reader(f):
                tail, ns, nc, i, n, r = map(int, row)
                key = tail, ns, nc, i
                assert key not in data and 0 <= i < ns and n > r > 0
                data[key] = n - r
    return data


def run(work):
    data = strips(work)
    result = []
    for order, (ns, nc) in enumerate(SERIES[2:], start=3):
        grid = divisions(ns, nc)
        aux = 3 * (ns * 783 - 4 * 98)
        internal = core(grid) if aux <= 105000 else 0
        parts = []
        for t, label in enumerate(("main", "tail")):
            s, c = grid[label]
            sizes = [data.pop((t, s, c, j), 0) for j in range(1 - t, s)]
            parts.append([sum(x > 0 for x in sizes), 3 * sum(sizes)])
        lower = aux + internal + sum(x[1] for x in parts)
        result.append(
            {
                "index": order,
                "mesh": [ns, nc],
                "auxiliary": aux,
                "vertical": internal,
                "main": parts[0],
                "tail": parts[1],
                "lower": lower,
            }
        )
    assert not data
    return result


if __name__ == "__main__":
    table = run(Path(sys.argv[1]))
    print(json.dumps(table, indent=2))
    raise SystemExit(not all(r["lower"] > 105000 for r in table))
