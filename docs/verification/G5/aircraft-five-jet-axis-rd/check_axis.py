"""Assemble only rib interior terms, using the projected web boundaries."""

import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import axes
import interior
import numpy as np
from web_action import rel

OUT = Path(os.environ["JET_AXIS"])
basic = interior.horizontal


def horizontal(m, i, n):
    if not m.part:
        return basic(m, i, n)
    return np.concatenate(list(axes.grid(m, i, n)), axis=1)


def collect():
    with np.load(OUT / "inside16-True.npz") as a, np.load(OUT / "inside18-True.npz") as b:
        load = rel(a["force"], b["force"])
        energy = float(abs(a["work"] / b["work"] - 1))
        mass = [float(x["mass"]) for x in (a, b)]
        delta = max(abs(m / 0.03806540674879487 - 1) for m in mass)
        work = max(
            float(abs((x["force"].ravel() @ interior.Z.ravel()) / x["work"] - 1)) for x in (a, b)
        )
        info = {
            "load": load,
            "energy": energy,
            "mass": mass,
            "mass_error": delta,
            "work": work,
            "count": [int(x["count"]) for x in (a, b)],
            "geometry": [json.loads((OUT / f"{k}.json").read_text()) for k in [16, 18]],
            "passed": load <= 1e-12 and energy <= 1e-12 and work <= 1e-12 and delta <= 1e-8,
        }
        print(json.dumps(info, indent=2, allow_nan=False))


if __name__ == "__main__":
    n = int(sys.argv[1])
    if n == 0:
        collect()
    else:
        with patch.object(interior, "horizontal", horizontal), patch.object(interior, "OUT", OUT):
            interior.run(n, True)
        (OUT / f"{n}.json").write_text(json.dumps(axes.STATS))
