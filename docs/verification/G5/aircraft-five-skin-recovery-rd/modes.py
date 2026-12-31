"""Probe the weak singular vector without dropping it, and a seam impulse."""

import json
import os
import sys
from pathlib import Path

import interface_rank
import numpy as np
from factor import OUT, solve_upper

DST = Path(os.environ["REPLAY"])


def factor(name):
    saved = {}

    def capture(frame, event, value):
        if frame.f_code is interface_rank.inspect.__code__ and event == "return":
            values = frame.f_locals
            for item in ("common", "root", "scale", "size", "keys"):
                saved[item] = values[item]

    sys.setprofile(capture)
    try:
        interface_rank.inspect(name)
    finally:
        sys.setprofile(None)
    return saved


def directions(name):
    block = factor(name)
    root = block["root"]
    common = block["common"]
    left, sigma, _ = np.linalg.svd(root / np.sqrt(block["scale"]), full_matrices=False)
    y = np.zeros((block["size"], 3))
    y[:, 0] = np.cos(np.arange(1, len(y) + 1))
    y[:, 0] /= np.linalg.norm(y[:, 0])
    y[common, 1] = left[:, -1]
    y[common[-1 if name == "rear" else -1170], 2] = 1.0
    x = np.zeros_like(y)
    x[common] = solve_upper(root, y[common])
    extent = []
    for i, ids in enumerate(block["keys"]):
        with np.load(OUT / f"{name}{i}.npz") as src:
            d, b = src["d"], src["b"]
        private = ids[: len(d)]
        shared = ids[len(d) :]
        x[private] = solve_upper(d, y[private] - b @ x[shared])
        extent.append(np.max(abs(x[private, 2])))
    np.savez(DST / f"{name}-coordinates.npz", x=x, y=y, common=common, root=root)
    return {
        "sigma": sigma[-1],
        "max_abs": np.max(abs(x), axis=0).tolist(),
        "rows": extent,
        "over": int(sum(v > 1e-12 for v in extent)),
    }


if __name__ == "__main__":
    print(json.dumps(directions(sys.argv[1]), indent=2, allow_nan=False))
