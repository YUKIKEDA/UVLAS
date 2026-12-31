"""Collect skin strips, add the 16 beam elements and check the global action."""

import json
import os
from pathlib import Path

import assembled
import numpy as np
from capture import beam
from measure import rel
from wing_blocks import DATA, OUT, layout

SHARED = np.arange(96, 96 + 1169 * 3)
END = 96 + 8009 * 3
TOTAL = 61623


def beams():
    nodes, length, section, _ = beam(Path(os.environ["BUILD"]) / "plate-inputs/five")
    return assembled.cpp(nodes, length, section)


def read(row):
    return np.load(OUT / f"wing{row}.npy", mmap_mode="r")


def action(x, ks, *, omit=False):
    force = np.zeros_like(x)
    force[:96] = assembled.assemble(ks) @ x[:96]
    for row in range(16):
        idx = layout(row)[1]
        a = read(row)
        local = x[idx]
        f = a @ local
        if omit:
            # Local numbering is PG, auxiliary, beam.
            lo = len(SHARED) + (1368 if row else 0)
            hi = len(idx) - (12 if row else 6)
            f[:lo] -= a[:lo, lo:hi] @ local[lo:hi]
            f[lo:hi] -= a[lo:hi, :lo] @ local[:lo]
        force[idx] += f
    return force


def inputs(ks):
    with np.load(DATA) as src:
        u = src["u"]
    forces = []
    b = assembled.assemble(ks) @ u[:96]
    for n in (16, 18):
        f, _ = assembled.skin(n)
        f[:96] += b
        forces.append(f)
    return u, np.column_stack(forces)


def check():
    ids = [layout(i)[1] for i in range(16)]
    assert np.array_equal(np.unique(np.concatenate(ids)), np.arange(TOTAL))
    counts = 0
    storage = 0
    for j, idx in enumerate(ids):
        assert len(idx) == len(np.unique(idx))
        assert np.array_equal(idx[:3507], SHARED)
        for i, other in enumerate(ids[:j]):
            overlap = np.intersect1d(idx, other)
            assert len(overlap) == 3507 + 297 * (i + 1 == j)
        with np.load(OUT / f"strip{j}.npz") as src:
            assert np.array_equal(src["idx"], idx)
            counts += int(src["count"])
        storage += read(j).nbytes
    assert counts == 410624
    ks = beams()
    u, rhs = inputs(ks)
    force = action(u, ks)
    records = {
        "storage": storage,
        "points": counts,
        "omitted": rel(action(u, ks, omit=True), rhs[:, 0]),
    }
    for key, f in zip((16, 18), rhs.T, strict=True):
        records[key] = {
            "beam": rel(force[:96], f[:96]),
            "pg": rel(force[96:END], f[96:END]),
            "auxiliary": rel(force[END:], f[END:]),
            "all": rel(force, f),
            "work": rel(force @ u, f @ u),
        }
    print(json.dumps(records, indent=2, allow_nan=False))


if __name__ == "__main__":
    check()
