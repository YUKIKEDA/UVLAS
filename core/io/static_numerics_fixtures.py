"""Vary only FD-10 fields in the static plate case and retain the SI binding."""

import hashlib
import json
import struct
import sys
from fractions import Fraction
from pathlib import Path


def make(root, dest, label):
    base = "millimetres" if label == "scales" else "zero"
    case = json.loads((root / (base + ".json")).read_bytes())
    side = json.loads((root / (base + ".si")).read_bytes())
    policy = case["numerics"]
    rule = policy["quadrature"]["structure"]
    newton = policy["newton"]
    scales = policy["scales"]
    if label == "fractional-time":
        case["resources"].update(maximum_wall_seconds=2.0000000019, maximum_total_iterations=0)
    if label == "huge-time":
        case["resources"]["maximum_wall_seconds"] = 18446744074
    if label == "high":
        rule.update(
            surface_degree=36,
            thickness_points=9,
            independent_surface_degree=37,
            independent_thickness_points=10,
            absolute=4e-15,
            relative=3e-14,
            maximum_subdivisions=0,
        )
        newton.update(
            maximum_iterations=13,
            maximum_line_searches=7,
            absolute=0,
            relative=5e-15,
            correction=2e-14,
            minimum_step=1,
        )
    if label == "scales":
        scales[0].update(values=[10, 20, 30], targets=[{"kind": "shell", "id": "1"}])
        scales[5]["values"] = [4000, 5000, 6000]
    if label == "equal":
        rule["independent_surface_degree"] = rule["surface_degree"]
    if label == "lower":
        rule["independent_thickness_points"] = rule["thickness_points"] - 1
    if label == "large":
        rule["maximum_subdivisions"] = 2**32
    if label == "zero-step":
        newton["minimum_step"] = 0
    if label == "large-step":
        newton["minimum_step"] = 1.00001
    if label == "negative":
        newton["correction"] = -1e-30
    if label == "budget":
        rule["absolute"] = -1e-20
    if label == "force":
        scales[5]["values"][2] = 0
    if label == "constraint":
        scales[8]["constraint"]["multiplier_work_scale"] = -1
    if label == "duplicate":
        scales[1]["field"] = "shell_position"
        for row in side["quantities"]:
            if row["path"].startswith("/numerics/scales/1/"):
                row["dimension"] = [1, 0, 0, 0]
    if label == "absent":
        scales.pop()
        side["quantities"] = [
            r for r in side["quantities"] if not r["path"].startswith("/numerics/scales/8/")
        ]
    if label == "missing":
        del newton["absolute"]
    if label == "incomplete":
        del rule["maximum_subdivisions"]
    raw = json.dumps(case, separators=(",", ":")).encode()
    side.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
    (dest / (label + ".json")).write_bytes(raw)
    (dest / (label + ".si")).write_bytes(json.dumps(side).encode())


out = Path(sys.argv[2])
out.mkdir(exist_ok=True, parents=True)
for name in [
    "original",
    "fractional-time",
    "huge-time",
    "high",
    "scales",
    "equal",
    "lower",
    "large",
    "zero-step",
    "large-step",
    "negative",
    "budget",
    "force",
    "constraint",
    "duplicate",
    "absent",
    "missing",
    "incomplete",
]:
    make(Path(sys.argv[1]), out, name)


# Independent precision record for the fully prepared static plate.
def frame(data):
    return struct.pack("<Q", len(data)) + data


def rational(value):
    q = Fraction(value)
    return frame(str(q.numerator).encode("ascii")) + frame(str(q.denominator).encode("ascii"))


policy = json.loads((out / "high.si").read_bytes())
rows = policy["quantities"]
payload = bytearray(struct.pack("<Q", len(rows)))
for row in sorted(rows, key=lambda item: item["path"].encode()):
    payload.extend(frame(row["path"].encode()))
    payload.extend(struct.pack("<4h", *row["dimension"]))
    for field in ("si_scale", "absolute", "relative"):
        payload.extend(rational(row[field]))
(out / "si-record.bin").write_bytes(payload)

# Bind the same physical inputs to different Case bytes and permute the SI file.
case = json.loads((out / "high.json").read_bytes())
model = json.dumps(case, sort_keys=True, indent=2).encode()
(out / "reordered.json").write_bytes(model)
policy.update(source_byte_count=len(model), source_sha256=hashlib.sha256(model).hexdigest())
rows.reverse()
rows[0]["si_scale"] = {"numerator": "2", "denominator": "2"}
rows[0]["absolute"] = "10e-25"
rows[0]["relative"] = "0.1e-23"
(out / "reordered.si").write_text(json.dumps(policy), encoding="utf-8")
for field in ("si_scale", "absolute", "relative"):
    original = rows[0][field]
    rows[0][field] = "2" if field == "si_scale" else "2e-24"
    (out / (field + ".si")).write_text(json.dumps(policy), encoding="utf-8")
    rows[0][field] = original
