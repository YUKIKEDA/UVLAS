"""Check all reduced columns directly on the physical uncut web end."""

import json
import sys
from pathlib import Path

import mesh
import numpy as np
from assemble import spaces
from edge import RADIUS, REAR, STEP, G, invert, start
from geometry import SCALE, B
from scipy.optimize import brentq
from variational import bound


def run(strip, common, out, order):
    r = np.linspace(-RADIUS, brentq(start, -RADIUS, RADIUS, xtol=1e-19), 17)
    x = 0.26 + r / G
    y = -REAR * r / G
    _, a, v = invert(x, y)
    c = 0.4 - v / 6
    s = 100 * (a - 3 * c / 5) - 1
    t = 8 * v / STEP - 1
    beta = (0.1 + B * y - x) / SCALE
    w = 2 * (beta - bound(v, -1)[0]) / (-0.002 - bound(v, -1)[0])
    assert np.all((w >= 0) & (w <= 1))
    u = mesh.basis(4, tuple(2 * v / STEP))[0][:, 1:]
    z = (u[:, :, None] * mesh.basis(6, tuple(w))[0][:, None, :]).reshape(len(r), 28)
    weights = np.column_stack(spaces(common, "coupled", 0, order))[945:1270]
    with np.load(strip / "coupled-3.npz") as f:
        use = f["keys"] // 3072 == 0
        coeff = f["q"][use] @ weights
        keys = f["keys"][use] % 3072
    p = (c - 2 * a) / 5
    q = 0.04 - (REAR + 13 / 120) * p - a / 30
    scales = np.stack((np.ones_like(a), -0.5 / (1 + p * p + q * q) ** 1.5, np.full_like(a, 0.25)))
    basis = scales[keys // 1024].T * s[:, None] ** (keys // 32 % 32) * t[:, None] ** (keys % 32)
    pg = basis @ coeff
    with np.load(out / f"projection{order}.npz") as f:
        keep = f["keep"]
    peak = np.max(abs(np.column_stack((pg, z)) @ keep))
    omit = np.max(abs(pg @ keep[:1210]))
    return {
        "pass": bool(peak <= 1e-9 < omit),
        "dimensionless": peak,
        "without_auxiliary": omit,
        "reduced_columns": len(keep.T),
    }


if __name__ == "__main__":
    print(
        json.dumps([run(*map(Path, sys.argv[1:]), i) for i in range(2)], indent=2, allow_nan=False)
    )
