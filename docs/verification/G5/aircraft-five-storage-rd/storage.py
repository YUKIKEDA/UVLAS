"""Count a proposed block structure without constructing its scalar matrix."""

import json
from collections import Counter
from itertools import combinations
from pathlib import Path

import mesh
import numpy as np
from tensor import slots


def members():
    rows = json.loads(Path("../aircraft-five-rd/ribs.json").read_text())
    panels = rows["members"]
    assert len(panels) == 10 and panels[0] == 17
    out = [set() for _ in range(16)]
    start = 12576
    for index, count in enumerate(panels):
        table = slots(count)
        for j, keys in enumerate(table):
            if index == 0:
                # Unnormalised integer mm (denominator count). The widened
                # interval includes the web-to-rib transfer on either side.
                lo, hi = 1200 * j - count, 1200 * (j + 1) + count
            else:
                centre = 300 * ((index - 1) // 3 + 1)
                lo, hi = (centre - 1) * count, (centre + 1) * count
            for i, row in enumerate(out):
                if 75 * i * count <= hi and 75 * (i + 1) * count >= lo:
                    row.update(map(int, start + keys))
        start += int(table.max()) + 1
    assert (start - 12576) * 3 == rows["internal"]
    return out


def strips():
    sets = members()
    fixed = mesh.SKIN[1:5, :7, 0].ravel()
    removed = set(map(int, np.r_[mesh.MISSING, fixed]))
    for i, row in enumerate(sets):
        for j in range(6):
            for h in (2 * i, 2 * i + 1):
                row.update(set(map(int, mesh.blocks(h, j))) - removed)
    assert len(set.union(*sets)) == 32 + 12500 + 7476
    groups = Counter()
    for key in set.union(*sets):
        spans = [j for j, row in enumerate(sets) if key in row]
        groups[min(spans), max(spans)] += 3
    groups[0, 15] += 3 * 1169
    for i in range(1, 16):
        groups[i, i] += 3 * 456
    tail = Counter({(0, 6): 3 * 468})
    for i in range(7):
        tail[i, i] = 3 * 642
    assert groups.total() == 84051 and tail.total() == 14886
    return groups, tail


def eliminate(sizes, order):
    adj = {a: {b for b in sizes if a != b and max(a[0], b[0]) <= min(a[1], b[1])} for a in sizes}
    lower = 0
    for k in order:
        neighbors = adj.pop(k)
        n = sizes[k]
        lower += n * (n + 1) // 2 + n * sum(sizes[j] for j in neighbors)
        for j in neighbors:
            adj[j].remove(k)
        for a, b in combinations(neighbors, 2):
            adj[a].add(b)
            adj[b].add(a)
    assert not adj
    return 2 * lower - sizes.total()


def layout(sizes):
    order = sorted(sizes, key=lambda a: (a[1], -a[0]))
    largest = order[-1][1]
    widths = [sum(n for (lo, hi), n in sizes.items() if lo <= i <= hi) for i in range(largest + 1)]
    shared = [sum(n for (lo, hi), n in sizes.items() if lo <= i < hi) for i in range(largest)]
    graph = sum(n * n for n in widths) - sum(n * n for n in shared)
    first = eliminate(sizes, order)
    mutation = eliminate(sizes, order[-1:] + order[:-1])
    assert first == graph and first < mutation == sizes.total() ** 2
    return {
        "widths": widths,
        "shared": shared,
        "n": sizes.total(),
        "entries": graph,
        "filled": first,
        "reversed": mutation,
    }


def forecast(n, entries, fill, lift):
    # Allocate separate U and L, including both diagonals, two permutations.
    indices = 8 * (entries + n + 1)
    factors = 16 * (fill + n) + 16 * (n + 1) + 16 * n
    three = 24 * entries + indices
    total = three + factors + lift
    return {
        "shared": three,
        "separate": three + 2 * indices,
        "factors": factors,
        "lift": lift,
        "subtotal": total,
        "separate_total": total + 2 * indices,
        "left48": 48 * 2**30 - total,
        "left24": 24 * 2**30 - total,
    }


def run():
    main, tail = [layout(g) for g in strips()]
    n = main["n"] + tail["n"]
    raw = json.loads(Path("../aircraft-five-retain-rd/joint-action.json").read_text())
    assert raw["pass"] and all(r["dofs"] == n for r in raw["orders"])
    lift = raw["orders"][0]["bytes"]
    entries = main["entries"] + tail["entries"]
    return {
        "main": main,
        "tail": tail,
        "n": n,
        "dense_one": 8 * n * n,
        "entries": entries,
        **{
            key: forecast(n, entries, main[key] + tail[key], lift) for key in ("filled", "reversed")
        },
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
