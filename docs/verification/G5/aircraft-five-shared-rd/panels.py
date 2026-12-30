"""Recreate the inspected strip subspaces and retain actual boundary rows."""

import json
import sys
from pathlib import Path

import numpy as np
from projected import constraints, entries
from weak import fixed, spaces


def build(folder, tip, dest, base, i):
    a, b = constraints(folder, base, i)
    live = set()
    for p in range(5):
        with np.load(folder / f"{base}-{5 * i + p}.npz") as f:
            live.update(k for _, k, _ in entries(base, i, p, f["keys"]) if k >= 20480)
    keys = np.array(sorted(live)) - 20480
    assert len(keys) == len(b)
    _, r, _, _, t, count = map(
        int, (folder / f"{base}-rank.log").read_text().splitlines()[i].split()
    )
    is_tip = base == "tail" and i == 6
    if not is_tip:
        data, chord, transforms = fixed(folder, base, i)
        expected = json.loads((folder / f"{base}-{i}.weak").read_text())
    for reverse, label in enumerate(["forward", "reverse"]):
        if is_tip:
            with np.load(tip / f"{label}.npz") as f:
                inner, seam = f["inside"], f["boundary"]
        else:
            inner, seam, stats = spaces(
                data, chord, transforms, r=r, t=t, a=a, b=b, reverse=reverse
            )
            assert stats == expected[label]
        assert inner.shape == (1595, count) and seam.shape == (1595, t)
        np.savez(
            dest / f"{base}-{i}-{reverse}.npz",
            seam=seam,
            inside=inner,
            keys=keys,
            b=b @ seam,
            core=max(np.max(abs(a @ inner)), np.max(abs(b @ inner))),
            chord=a @ seam,
        )
    print(base, i, flush=True)


if __name__ == "__main__":
    folder, tip, dest, offset, step = sys.argv[1:]
    for k in range(int(offset), 23, int(step)):
        build(
            Path(folder),
            Path(tip),
            Path(dest),
            "coupled" if k < 16 else "tail",
            k if k < 16 else k - 16,
        )
