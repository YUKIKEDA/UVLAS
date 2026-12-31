"""Keep vertical and beam neighbours through their last loaded strip."""

import json
import os
from pathlib import Path

import junction
import layers
import numpy as np
from supports import chart
from wing_blocks import layout

N = 84051
OUT = Path(os.environ["JET_FRONT"])


def geometry():
    records = []
    for i in range(16):
        records.append({"ids": set(layout(i)[1]), "files": [], "inner": []})
    for j in range(44):
        rows = set()
        for p in sorted(junction.OUT.glob(f"{j}-*.npz")):
            with np.load(p) as d:
                r = chart(d)
                rows.add(r)
                records[r]["files"].append(p.name)
                records[r]["ids"].update(d["beam"])
                records[r]["ids"].update((61623 + 3 * d["inner"][:, None] + np.arange(3)).ravel())
        with np.load(layers.OUT / f"block{j}.npz") as d:
            r = max(rows)
            records[r]["inner"].append(j)
            records[r]["ids"].update(d["idx"] + 61623)
    return records


def plan():
    items = geometry()
    remaining = set(range(N))
    owner = np.full(N, -1)
    for r in reversed(range(16)):
        owner[list(items[r]["ids"])] = r
    assert min(owner) >= 0
    seq = []
    above = set()
    for r in reversed(range(16)):
        item = items[r]
        idx = layout(r)[1]
        raw = np.r_[idx, sorted(item["ids"] - set(idx))].astype(int)
        present = above | item["ids"]
        rest = np.where(owner == r)[0]
        assert set(rest) <= present and set(rest) <= remaining
        remaining -= set(rest)
        above = present - set(rest)
        ids = np.r_[rest, sorted(above)].astype(int)
        np.savez(
            OUT / f"layout{r}.npz",
            ids=ids,
            raw=raw,
            cut=len(rest),
            files=item["files"],
            inner=np.array(item["inner"], int),
        )
        seq.append(
            {"row": r, "loaded": len(raw), "rest": len(rest), "keep": len(above), "front": len(ids)}
        )
    assert not remaining and not above
    print(json.dumps(seq, indent=2))


if __name__ == "__main__":
    plan()
