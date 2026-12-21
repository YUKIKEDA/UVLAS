"""Reproduce the two independent initial-rate rows used by the C++ test."""

import contextlib
import io
import json
import runpy
import sys
from pathlib import Path

import numpy as np

root = Path(sys.argv[1]).resolve()
src = root / "docs/verification/IM-03/two-wing-initial-rate"
# The A42 script verifies its own two recorded controls on the way to exposing
# the independent operators. Neither control defines the reference loads here.
saved = sys.argv
try:
    sys.argv = [
        str(src / "check.py"),
        str(root),
        str(src / "loads.json"),
        str(src / "omitted-loads.json"),
    ]
    with contextlib.redirect_stdout(io.StringIO()):
        ref = runpy.run_path(sys.argv[0])
finally:
    sys.argv = saved


def reference(speed):
    t = 1j * ref["step"]
    q, bound, _ = ref["moved"](t)
    wake = ref["flatten"](
        [
            np.stack(
                [g[-1] + [0, 0, t / 16 if i == 0 else 0], g[-1] + [speed * t, 0, 0]]
            )
            for i, g in enumerate(ref["grids"])
        ]
    )
    op, transport = (
        ref["dot"](ref["panels"](q, corners), ref["n"][:, None, :])
        for corners in (bound, wake)
    )
    gamma = np.linalg.solve(op.real, ref["rhs"])
    first = op.imag / t.imag @ gamma
    birth = transport.imag / t.imag @ gamma[ref["te"]]
    rate = np.linalg.solve(op.real, -first - birth)
    if speed == 20:
        assert np.array_equal(rate, ref["rate"])
    contributions = list(ref["edges"].values())
    for g, quad in zip(rate, ref["flatten"](ref["grids"]), strict=True):
        for indices in ([0, 2, 1], [0, 3, 2]):
            x, y, z = quad[indices]
            contributions.append(
                ((x + y + z) / 3, 1.2 * g * np.cross(y - x, z - x) / 2)
            )
    positions, forces = zip(*contributions, strict=True)
    return {
        "rate": rate.tolist(),
        "force": np.sum(forces, axis=0).tolist(),
        "moment": np.cross(positions, forces).sum(axis=0).tolist(),
    }


for speed in (20, 10):
    print(json.dumps(reference(speed), allow_nan=False))
