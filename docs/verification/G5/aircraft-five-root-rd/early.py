"""Impose the admissible cell and nodal coefficients along with chord and root equations."""

import sys
from pathlib import Path

import numpy as np
from projected import entries
from volume import extract
from volume_basis import UNIT
from weak import fixed


def run(strip, whole):
    rows, _, _ = fixed(strip, "coupled", 0)
    # Keep the chord equations, bond and the start edge, never the end edge.
    # For a root panel, each of the 4 pieces maps to its native span coordinate.

    keys = set()
    for p in range(5):
        with np.load(strip / f"coupled-{p}.npz") as data:
            keys.update(k for _, k, _ in entries("coupled", 0, p, data["keys"], exact=True))
    rows = [row for key, row in zip(sorted(keys), rows, strict=True) if key < 25600]
    cell = {3072 + j: {1595 + j: UNIT} for j in range(28)}
    with (strip / "coupled-3.fixed").open() as f:
        for j, line in enumerate(f):
            items = iter(map(int, line.split()))
            for k, val in zip(items, items, strict=True):
                if k < 3072:
                    cell.setdefault(k, {})[945 + j] = val
    for order in range(2):
        allowed = extract(whole / f"kernel{order}.txt", 768, keep=True)
        extra = {k: col.copy() for k, col in cell.items()}
        for i, col in enumerate(allowed.values()):
            for k, x in col.items():
                extra[k][1623 + i] = -((x + (1 << 319)) >> 320)
        assert len(allowed) == 22
        with (whole / f"early{order}.rows").open("w") as out:
            for row in [*rows, *extra.values()]:
                print(" ".join(f"{k} {x}" for k, x in row.items() if x), file=out)


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    run(*map(Path, sys.argv[1:]))
