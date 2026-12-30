"""Lift exactly matched interface polynomials and remove shorter supports."""

import json
import sys
from pathlib import Path

import numpy as np
import volume
from assembled import verify


def place(lower, row, length):
    columns = []
    for (i, n), block in lower.items():
        if row <= i and i + n <= row + length:
            first = 1270 * (i - row)
            active = np.zeros((1270 * length, block.shape[1]))
            active[first : first + len(block)] = block
            columns.append(active)
    if not columns:
        return None
    return np.column_stack(columns)


def modes(work, lifts, row, n, reverse):
    path = work / f"{row}-{n}-{reverse}.common"
    if path.stat().st_size == 0:
        return None
    keys, u = volume.extract(path, 768)
    # The first and last boundary of each group are fixed unless it ends at the free tip.
    edges = np.zeros((104 * (n + 1) + (312 if row + n == 16 else 0), u.shape[1]))
    edges[keys + 104] = u
    fields = []
    for j in range(n):
        rt, target, s = lifts[row + j]
        values = target @ edges[104 * j : 104 * j + target.shape[1]]
        fields.append(rt @ (values / s[:, None]))
    return np.vstack(fields)


def build(work, reverse):
    lifts = []
    local = {}
    for row in range(16):
        with np.load(work / f"{row}-{reverse}.lift.npz") as d:
            lifts.append((d["right"], d["target"], d["s"]))
            local[row, 0] = d["core"]
    joined = {}
    scales = []
    for length in (1, 2, 3):
        for row in range(17 - length):
            v = modes(work, lifts, row, length, reverse)
            if v is None:
                continue
            q, r = np.linalg.qr(v, mode="reduced")
            scale = float(np.linalg.cond(r))
            scales.append(scale)
            previous = place(joined, row, length)
            if previous is not None:
                u, s, _ = np.linalg.svd(q.T @ previous)
                if min(s) < 1e-8:
                    raise ValueError("missing shorter support")
                q = q @ u[:, len(s) :]
            joined[row, length] = q
            print(reverse, row, length, v.shape[1], q.shape[1], scale, file=sys.stderr, flush=True)
    return {**local, **joined}, max(scales)


def gather(modes, row):
    offset = 0
    ids = []
    active = []
    for (i, n), block in modes.items():
        count = block.shape[1]
        if i <= row < i + max(n, 1):
            first = 1270 * (row - i)
            ids.append(offset + np.arange(count))
            active.append(block[first : first + 1270])
        offset += count
    if offset != 4404:
        raise ValueError("global dimension")
    return np.concatenate(ids), np.column_stack(active)


def check(source, work):
    maps = []
    summaries = []
    for direction in (0, 1):
        modes, scale = build(work, direction)
        blocks = [gather(modes, i) for i in range(16)]
        if direction == 0:
            for i, (ids, t) in enumerate(blocks):
                np.savez(work / f"map{i}.npz", ids=ids, transform=t)
        maps.append(modes)
        summaries.append(dict(lift_condition=scale, **verify(source, blocks)))
    angles = {}
    for (row, n), a in maps[0].items():
        b = maps[1][row, n]
        sine = float(np.linalg.norm(b - a @ (a.T @ b), ord=2))
        angles.setdefault(n, []).append(sine)
    return {
        "results": summaries,
        "sine": angles,
        "stable": max(max(v) for v in angles.values()) <= 1e-6,
    }


if __name__ == "__main__":
    data = check(Path(sys.argv[1]), Path(sys.argv[2]))
    print(json.dumps(data, indent=2, allow_nan=False))
    raise SystemExit(not (data["stable"] and all(d["verified"] for d in data["results"])))
