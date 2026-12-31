"""Retain the high precision basis before the volume QR and verify the float basis."""

import sys
from pathlib import Path

import numpy as np
from volume import extract

BITS = 448
UNIT = 1 << BITS


def run(folder, base, i):
    columns = extract(folder / f"{base}-{i}.vol", BITS, keep=True)
    keys = np.array(sorted({k for c in columns.values() for k in c}))
    places = {key: j for j, key in enumerate(keys)}
    raw = np.zeros((len(keys), len(columns)))
    with (folder / f"{base}-{i}.fixed").open("w") as dest:
        for j, column in enumerate(columns.values()):
            pairs = []
            for k, x in column.items():
                raw[places[k], j] = x / UNIT
                pairs.extend((str(k), str(x)))
            print(" ".join(pairs), file=dest)
    q, r = np.linalg.qr(raw)
    path = folder / f"{base}-{i}.npz"
    if path.exists():
        with np.load(path) as f:
            assert np.array_equal(keys, f["keys"])
            assert np.array_equal(q, f["q"])
            assert np.array_equal(r, f["r"])
    else:
        np.savez(path, keys=keys, q=q, r=r)
    print(base, i, len(columns), flush=True)


if __name__ == "__main__":
    work, start, step = sys.argv[1:]
    for index in range(int(start), 115, int(step)):
        run(Path(work), "coupled" if index < 80 else "tail", index if index < 80 else index - 80)
