"""Sum the four partial forces before testing whole-aircraft virtual work."""

import json
import sys
from pathlib import Path

import numpy as np
from elastic import OUT, save

parts = {
    "skin": slice(0, 61623),
    "spar": slice(0, 96),
    "vertical": slice(0, 84051),
    "aft": slice(84051, 98937),
}
with np.load(Path(sys.argv[1]) / "vectors.npz") as case:
    u = case["u"]
f = np.zeros((98937, 2))
reference = []
contributions = []
for name, s in parts.items():
    info = json.loads((OUT / f"{name}.json").read_text())
    assert info["passed"]
    with np.load(OUT / f"{name}.npz") as data:
        assert np.array_equal(data["u"], u[s])
        f[s] += data["f"]
        contributions.append(u[s] @ data["f"])
    reference.append(info["direct"])
direct = np.sum(reference, axis=0)
omit = abs(u @ f - np.array(contributions) - direct) / (1e-9 + 1e-5 * abs(direct))
passed = save("total", u, f, direct, None, order=list(parts), omit_part=omit)
raise SystemExit(not passed)
