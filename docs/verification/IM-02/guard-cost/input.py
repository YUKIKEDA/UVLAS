"""Feed the two exact witnesses and the independently computed S13 radii to cost.cpp."""

import json
from fractions import Fraction
from pathlib import Path

base = Path(__file__).resolve().parents[1]
cases = json.loads((base / "r05-point/result.json").read_bytes())
bounds = json.loads((base / "material-guard/guard.json").read_bytes())
for i, (case, guard) in enumerate(zip(cases, bounds, strict=True)):
    assert case["state"] == guard["state"] == str(i)
    print(*case["F"], case["point"]["w"])
    print(*(float(Fraction(x)) for x in [*case["F"], case["point"]["w"]]))
    print(*case["force_N"], *case["tangent_N_m"], *guard["bound"])
