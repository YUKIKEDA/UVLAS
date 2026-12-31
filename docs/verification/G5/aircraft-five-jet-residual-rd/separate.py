"""Apply the pre-projection member matrices to the initial solution in extended precision."""

import os
from pathlib import Path

import connected
import junction
import layers
import numpy as np
from apply_border import arrays
from residual import LOAD, OUT, R
from wing_blocks import layout, mapping


def assemble(v):
    q = np.zeros((12576 + 16 * 1595, 15), dtype=R)
    q[:32] = v[:96].reshape(32, 15)
    for r in range(16):
        nodes, idx = layout(r)
        t = mapping(r).astype(R)
        local = v[idx[: -(12 if r else 6)]].reshape(-1, 15)
        core = t @ local[: t.shape[1]]
        q[nodes] = np.vstack([core[1595:], local[t.shape[1] :]])
        q[12576 + 1595 * r : 12576 + 1595 * (r + 1)] = core[:1595]
    return q.reshape(-1, 5)


def back(external, force):
    raw = external.reshape(-1, 15)
    with np.load(Path(os.environ["ASSEMBLY"]) / "fields.npz") as src:
        fixed, free = src["fixed"], src["free"]
    force[:96] += external[:96]
    force[24123:61623] += raw[free].reshape(-1, 5)
    for row in range(16):
        t = mapping(row).astype(R)
        patch = raw[12576 + row * 1595 : 12576 + (row + 1) * 1595]
        coeff = np.vstack([patch, raw[fixed]]) if not row else patch
        ids = layout(row)[1][: 3 * t.shape[1]]
        force[ids] += (t.T @ coeff).reshape(-1, 5)


def run():
    with np.load(LOAD / "solution.npz") as data:
        x = data["q"].astype(R)
    f = np.zeros_like(x)
    f[:96] = connected.assembled.assemble(connected.beams()).astype(R) @ x[:96]
    for row in range(16):
        ids = layout(row)[1]
        a = connected.read(row)
        for start in range(0, len(ids), 192):
            sl = slice(start, start + 192)
            f[ids[sl]] += a[sl].astype(R) @ x[ids]
        print(row, flush=True)
    q = assemble(x)
    external = np.zeros_like(q)
    for j in range(44):
        with np.load(layers.OUT / f"block{j}.npz") as data:
            ids = data["idx"] + 61623
            f[ids] += data["k"].astype(R) @ x[ids]
        for path in sorted(junction.OUT.glob(f"{j}-*.npz")):
            with np.load(path) as src:
                ext, inner, edge, coupling = arrays(src)
            inner += 61623
            k = coupling.astype(R)
            external[ext] += edge.astype(R) @ q[ext] + k @ x[inner]
            f[inner] += k.T @ q[ext]
        print("member", j, flush=True)
    back(external, f)
    # The tail is independent and was not reassembled into the wing strips.
    np.save(OUT / "parts-wing.npy", f[:84051])


if __name__ == "__main__":
    run()
