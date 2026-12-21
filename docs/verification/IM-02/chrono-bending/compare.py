"""Compare a UVLAS two-word observation with independent ANCF tip and support results."""

import csv
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

d = Path(sys.argv[1])
c = json.loads((d / "n4.json").read_bytes())
p = Q(c["pressure"])
assert p == -Q(1, 2**21)
case = json.loads((d / "case.json").read_bytes(), parse_float=Q)
assert case["model"]["shells"][0]["loads"][0]["spatial"]["value"] == [0, 0, p]
assert case["observations"][0]["point"]["coordinates"] == [1, Q(1, 2), 0]
assert case["observations"][1]["origin"] == [2, 1, 3]
assert json.loads((d / "results/status.json").read_bytes())["completed"]
with (d / "results/observations.csv").open(newline="") as f:
    rows = list(csv.DictReader(f))
assert [(int(r["observation"]), int(r["component"])) for r in rows] == [
    (i, j) for i, n in ((1, 3), (2, 6)) for j in range(n)
]
values = []
for i, (row, ref) in enumerate(zip(rows, c["tip"] + c["support"], strict=True)):
    assert row["unit"] == ("m", "N", "N*m")[i // 3]
    assert row["basis"] == "world" and row["representation"] == "two_word"
    scale = Q(2) ** int(row["exponent2"])
    hi, lo, r = [Q(float(row[k])) * scale for k in ("value_hi", "value_lo", "radius")]
    v = hi + lo
    assert r >= 0
    values.append(v)
    print(
        ("ux", "uy", "uz", "Fx", "Fy", "Fz", "Mx", "My", "Mz")[i],
        float(v),
        ref,
        float(abs(v - Q(ref)) + r),
    )
    if i >= 3:
        assert abs(v - Q(ref)) + r < Q(1, 10**12)
assert values[2] < 0 and c["tip"][2] < 0
print("relative_z_to_chrono", float(values[2] / Q(c["tip"][2]) - 1))
for name, factor in [("reverse", -1), ("half", 0.5)]:
    ctrl = json.loads((d / (name + ".json")).read_bytes())
    assert Q(ctrl["pressure"]) == factor * p
    assert abs(ctrl["tip"][2] - factor * c["tip"][2]) < 1e-12
    assert abs(ctrl["support"][2] + float(p) * factor / 50) < 1e-13
    assert abs(ctrl["support"][2] - values[5]) > 1e-9


# The residual from a single UVLAS grid is not a discretization error bound.
grid_errors = []
for n in (2, 4, 8, 16, 32):
    x = json.loads((d / f"n{n}.json").read_bytes())
    assert x["divisions"] == n and Q(x["pressure"]) == p
    assert x["tip"][2] < 0
    assert all(
        abs(float(v) - r) < 1e-12 for v, r in zip(values[3:], x["support"], strict=True)
    )
    err = abs(x["tip"][2] - float(values[2]))
    grid_errors.append(err)
    print(n, x["tip"][2], err, err / abs(x["tip"][2]), n * n * err)
assert all(a > b for a, b in zip(grid_errors[:-1], grid_errors[1:], strict=True))
