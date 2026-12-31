"""Seven tail strips share 468 constrained interface coordinates."""

import json
from pathlib import Path

import aft
import numpy as np
import tail
from assemble import spaces
from elastic import basis
from factor import depth, split, thin


def panel(i, p):
    with np.load(tail.STRIP / f"tail-{5 * i + p}.npz") as f:
        keys, q = f["keys"], f["q"]
    blocks = []
    for cell in range(16):
        g, u, v, du, dv, _ = aft.coordinates(i, p, cell)
        phi = basis(keys, q, cell, u, v, du=du, dv=dv, g=g)
        blocks.append((depth(aft.MATERIAL(g)) @ phi[:, :3]).reshape(-1, q.shape[1]))
    return thin(np.vstack(blocks))


def row(i):
    core, bound = spaces(tail.COMMON, "tail", i, 0)
    raw = np.column_stack([core, bound])
    start = 0
    for p in range(5):
        r = panel(i, p)
        block = slice(start, start + len(r))
        raw[block] = r @ raw[block]
        start = block.stop
    assert start == 1595
    ids = np.r_[np.arange(4962)[tail.inside(i)], np.arange(468)]
    v = tail.states()[:, 3:][ids]
    record = split("rear", i, raw, ids, 642)
    record["work"] = np.sum((raw @ v) ** 2)
    return record


if __name__ == "__main__":
    rows = [row(i) for i in range(7)]
    ref = json.loads(Path("../aircraft-five-tail-rd/tail.json").read_text())["direct"][0][1][1]
    error = abs(sum(r["work"] for r in rows) - ref) / (1e-9 + 1e-5 * abs(ref))
    print(json.dumps({"rows": rows, "ratio": error}, indent=2, allow_nan=False))
    raise SystemExit(bool(error > 1))
