"""Recover the two independent velocity probes in volume coefficient order."""

import sys
from pathlib import Path

import numpy as np
from assemble import spaces


def states():
    ids = np.arange(1, 3 * 8009 + 1).reshape(8009, 3)
    return np.column_stack((np.sin(ids), np.cos(ids)))


def scatter(values, i, common, whole, retain, *, order):
    if i == 0:
        data = np.load(retain / f"first{order}.npy")
        return data[:1595] @ values[:1169]
    with np.load(whole / "early" / f"projection{order}.npz") as source:
        share = source["keep"][456:1210] @ values[:1169]
    core, bound = spaces(common, "coupled", i, order)
    offset = 1169 + (i - 1) * 456
    return core @ values[offset : offset + 456] + bound @ share


def run(strip, common, whole, retain, dest):
    q = states()
    with (dest / "probe.txt").open("w") as f:
        for i in range(16):
            z = np.column_stack([scatter(q, i, common, whole, retain, order=o) for o in (0, 1)])
            start = 0
            for p in range(5):
                n = 5 * i + p
                with np.load(strip / f"coupled-{n}.npz") as data:
                    names = data["keys"]
                    a = data["q"]
                coeff = a @ z[start : start + a.shape[1]]
                start += a.shape[1]
                assert np.all(np.diff(names) > 0) and np.isfinite(coeff).all()
                print(n + 1, len(names), file=f)
                np.savetxt(f, np.column_stack([names, coeff]), fmt=["%d"] + ["%.17g"] * 12)
            assert start == 1595


if __name__ == "__main__":
    run(*map(Path, sys.argv[1:]))
