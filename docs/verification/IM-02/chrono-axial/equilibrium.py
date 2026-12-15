"""V01: integrate constant edge traction and its moment independently."""

import csv
import json
from fractions import Fraction as F
from pathlib import Path

root = Path(__file__).resolve().parent
case = json.loads((root / "input/case.json").read_bytes(), parse_float=F)
origin = case["observations"][1]["origin"]
assert origin == [2, 1, 3]
d = F(1, 2**28)
pressure = F(200, 2) * (1 + d) * ((1 + d) ** 2 - 1)
assert case["model"]["shells"][0]["loads"][0]["spatial"]["value"] == [pressure, 0, 0]
# Centroid of a uniform edge load is at y=1/2 and z=0.
force = pressure * F(1, 50)
answers = [F(3, 4) * d, 0, 0, -force, 0, 0, 0, origin[2] * force, (F(1, 2) - origin[1]) * force]
with (root / "source/observations.csv").open(newline="") as stream:
    rows = list(csv.DictReader(stream))
assert [(int(r["observation"]), int(r["component"])) for r in rows] == [
    (i, j) for i, count in ((1, 3), (2, 6)) for j in range(count)
]
for i, (row, expected) in enumerate(zip(rows, answers, strict=True)):
    assert row["unit"] == ("m", "N", "N*m")[i // 3]
    assert row["basis"] == "world" and row["representation"] == "two_word"
    scale = F(2) ** int(row["exponent2"])
    hi, lo, radius = [F(float(row[k])) * scale for k in ("value_hi", "value_lo", "radius")]
    assert radius >= 0

    def matches(value):
        return abs(value - expected) + radius <= F(1, 10**12)

    assert matches(hi + lo)
    if expected:
        assert not matches(-hi - lo)
    print(i, float(expected), float(abs(hi + lo - expected) + radius))
