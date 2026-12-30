"""Check the complete pivoting pilot on the first strip only."""

import json
import sys
from pathlib import Path

import numpy as np
from projected import constraints, split
from volume_basis import UNIT
from weak import rotate


def check(folder):
    m = np.zeros((648, 1595))
    with (folder / "coupled-0-0.ech").open() as file:
        for i, line in enumerate(file):
            pairs = iter(line.split())
            for key, x in zip(pairs, pairs, strict=True):
                m[i, int(key)] = float(x)
    assert i == 647
    d, remaining = map(int, (folder / "coupled-0-0.gap").read_text().split())
    transforms = []
    for j in range(5):
        with np.load(folder / f"coupled-{j}.npz") as f:
            transforms.append(f["r"])
    a, b = constraints(folder, "coupled", 0)
    q, _, s = split(rotate(m, transforms), 648)
    k, z, _ = split(b @ q, 491)
    both = q @ np.column_stack([k, z])
    error = max(np.max(abs(a @ both)), np.max(abs(b @ both[:, :456])))
    gram = np.max(abs(both.T @ both - np.eye(both.shape[1])))
    return {
        "last": d / UNIT,
        "remaining": remaining / UNIT,
        "smallest": s[0],
        "residual": error,
        "gram": gram,
    }


if __name__ == "__main__":
    print(json.dumps(check(Path(sys.argv[1])), indent=2, allow_nan=False))
