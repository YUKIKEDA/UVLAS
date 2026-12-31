"""Evaluate the same last shared column independently with explicit depth samples."""

import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import evaluate
import numpy as np
from batch import OUT, PG, POWER, cells, coupled, mainwing, select


def check(order, start):
    with TemporaryDirectory(dir=OUT) as tmp:
        with (
            np.load(PG / "main-coordinates.npz") as src,
            np.load(POWER / "selected16.npz") as prior,
        ):
            key = src["common"]
            y = src["y"]
            y[key, 1] = prior["basis"][-len(key) :, -1]
            np.savez(Path(tmp) / "main-coordinates.npz", y=y, common=key, root=src["root"])
        data = mainwing.contact()
        with (
            patch.object(evaluate, "PG", Path(tmp)),
            patch.object(cells, "projected", coupled.projected),
        ):
            for row in range(start, start + 4):
                name = f"main{row}.npz"
                (Path(tmp) / name).symlink_to((PG / name).resolve())
                evaluate.strip(row, order, "single", data)


if __name__ == "__main__":
    n = int(sys.argv[1])
    select(n)
    check(n, int(sys.argv[3]))
