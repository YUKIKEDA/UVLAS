"""Generate test-only SI requests and an independent FD-01 dimensional/value audit.

Inputs are the frozen R-05 physical Cases only. No application modules or
catalog dumps are used. The policy below is from the R-05 test convert()
in tests/io/external_shell_cross_format_test.cpp. It is NOT a default.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections import Counter
from fractions import Fraction as F
from pathlib import Path

SIGNATURES = {
    "parametric": "b8e1b07ab58e8e5d1cb1d0d1f075ae8b763382f56de79de67dc6a3a434b41f49",
    "gmsh": "0cafe264e7afac5c72702a6091b35d24cf3addd3700309d823db8a3084c7191f",
    "nastran": "3c722f494be1f6693dfeb7700d745b7452bd8f5546faeab58126f4557ef5f692",
}
D = (0, 0, 0, 0)
L = (1, 0, 0, 0)
T = (0, 0, 1, 0)
A = (0, 0, 0, 1)
PRESSURE = (-1, 1, -2, 0)
DENSITY = (-3, 1, 0, 0)
VISCOSITY = (-1, 1, -1, 0)
FORCE = (1, 1, -2, 0)
MOMENT = (2, 1, -2, 0)
THICKNESS = "/model/geometry/0/thickness/values/"
TRACTION = "/model/shells/0/loads/0/spatial/value/1"
POLICY = {"si_scale": "1", "absolute": "1e-25", "relative": "1e-25"}


def quantities(case):
    """Enumerate the named physical fields of R-05 only, in Case source order."""
    # Each rational object has one identity. This mapping covers FD-02..05.
    fields = {}

    def declare(path, dimension, *shape):
        if not shape:
            if path in fields:
                raise ValueError(path)
            fields[path] = dimension
            return
        for i in range(shape[0]):
            declare(f"{path}/{i}", dimension, *shape[1:])

    g = "/model/geometry/0"
    for frame in (g + "/frame", "/model/supports/0/motion/origin"):
        declare(frame + "/origin", L, 3)
        declare(frame + "/rotation", D, 3, 3)
    declare(g + "/reference_length", L)
    for key in ("x0", "width", "skew"):
        declare(g + "/" + key, D)
    for key in ("domain", "thickness/vertices"):
        declare(g + "/" + key, D, 4, 2)
    declare(g + "/thickness/values", L, 4)
    for i in range(4):
        declare(f"{g}/boundaries/{i}/vertices", D, 2, 2)
    if case["model"]["geometry"][-1]["kind"] == "gmsh":
        declare("/model/geometry/1/reference/distance_budget", L)
        declare("/model/geometry/1/reference/normal_budget", D)
    for key, dim in (("young", PRESSURE), ("poisson", D), ("density", DENSITY)):
        declare("/model/materials/0/" + key, dim)
    layer = "/model/shells/0/layers/0"
    declare(layer + "/interval", D, 2)
    declare(layer + "/axis/direction/value", D, 3)
    declare(layer + "/axis/angle/value", A, 1)
    declare(layer + "/initial_green/value", D, 6)
    declare(layer + "/viscosity", VISCOSITY, 6, 6)
    declare("/model/shells/0/loads/0/spatial/value", PRESSURE, 3)
    declare("/model/shells/0/loads/0/multiplier/value", D, 1)
    declare("/model/supports/0/motion/translation/value", L, 3)
    declare("/model/supports/0/motion/rotation_vector/value", A, 3)

    # FD-09, FD-10: absolute values follow the observed component, unlike
    # relative limits and the dimensionless global error budget.
    def errors(groups, prefix, dims):
        for j, group in enumerate(groups):
            if group["status"] == "required":
                for k, dim in enumerate(dims):
                    declare(f"{prefix}/{j}/absolute/{k}", dim)
                    declare(f"{prefix}/{j}/relative/{k}", D)

    for i, obs in enumerate(case["observations"]):
        p = f"/observations/{i}"
        if obs["kind"] == "point":
            dims = [L] * 3
            declare(p + "/point/coordinates", D, 3)
        else:
            dims = [FORCE] * 3 + [MOMENT] * 3
            declare(p + "/origin", L, 3)
        declare(p + "/comparison/window", T, 2)
        for k, dim in enumerate(dims):
            declare(f"{p}/comparison/reference/uncertainty/{k}", dim)
            declare(f"{p}/budget/absolute/{k}", dim)
            declare(f"{p}/budget/relative/{k}", D)
            declare(f"{p}/budget/scale/{k}", dim)
        errors(obs["budget"]["groups"], p + "/budget/groups", dims)
    for name in ("geometry_error", "trace_error"):
        declare("/numerics/patch/" + name, L)
    for area, names in {
        "quadrature/structure": ("absolute", "relative"),
        "linear/accuracy": ("absolute", "relative", "backward"),
        "newton": ("absolute", "relative", "correction", "minimum_step"),
        "precision": ("projection_absolute", "projection_relative"),
    }.items():
        for name in names:
            declare(f"/numerics/{area}/{name}", D)
    declare("/numerics/scales/0/values", L, 3)
    declare("/numerics/scales/1/values", FORCE, 3)
    scales = "/numerics/scales/2/constraint"
    declare(scales + "/position/values", L, 3)
    declare(scales + "/multiplier_work_scale", MOMENT)
    declare(scales + "/reaction_force", FORCE, 3)
    declare(scales + "/reaction_moment", MOMENT, 3)
    errors(case["numerics"]["error_groups"], "/numerics/error_groups", [D])
    declare("/resources/maximum_wall_seconds", T)

    def visit(value, path):
        if path in fields:
            if type(value) is dict:
                value = F(int(value["numerator"]), int(value["denominator"]))
            yield path, fields.pop(path), F(value)
        elif type(value) is dict:
            for key, child in value.items():
                pointer = key.replace("~", "~0").replace("/", "~1")
                yield from visit(child, path + "/" + pointer)
        elif type(value) is list:
            for index, child in enumerate(value):
                yield from visit(child, f"{path}/{index}")

    yield from visit(case, "")
    if fields:
        raise ValueError(f"missing declarations {fields}")


def rounded_projection(value):
    """Independent exact-rational comparator for this finite SI data set."""
    exponent = 0
    if value:
        exponent = abs(value.numerator).bit_length() - value.denominator.bit_length()
        if abs(value) < F(2) ** exponent:
            exponent -= 1
    factor = F(2) ** exponent
    x = value / factor
    high = float(x)
    for words in (1, 2):
        low = 0.0 if words == 1 else float(x - F(high))
        center = F(high) + F(low)
        err = abs(x - center)
        radius = float(err)
        if F(radius) < err:
            radius = math.nextafter(radius, math.inf)
        if F(radius) * factor <= F(POLICY["absolute"]) * F(POLICY["si_scale"]) + F(
            POLICY["relative"]
        ) * abs(value):
            if center and not 1 <= abs(center) < 2:
                raise ValueError("unexpected center normalization")
            return {
                "words": words,
                "q": exponent,
                "high": high.hex(),
                "low": low.hex(),
                "minimum_radius_at_center": radius.hex(),
            }
    raise ValueError(f"conversion impossible: {value}")


def physics(case, values, path):
    length = values["/model/geometry/0/reference_length"]
    young = values["/model/materials/0/young"]
    density = values["/model/materials/0/density"]
    thickness = F(127, 50_000)
    if any(values[THICKNESS + str(i)] != thickness for i in range(4)):
        raise ValueError("thickness")
    stretch = F(1025, 1024)
    traction = young * stretch * (stretch**2 - 1) / 2
    area = length * thickness
    force = traction * area
    if values[TRACTION] != traction or density != 7850 or force != F(4167633984375, 4194304):
        raise ValueError("physical baseline")
    ref_bytes = path.read_bytes()
    if not all(
        obs["comparison"]["reference"]["source"]["sha256"] == hashlib.sha256(ref_bytes).hexdigest()
        for obs in case["observations"]
    ):
        raise ValueError("observation digest")
    record = json.loads(ref_bytes, parse_float=F)
    # Point on the center line of the fixed edge relative to (2,1,3) m.
    arm = (-1, 1, 1)
    reaction = (0, -force, 0)
    moment = tuple(
        arm[(k + 1) % 3] * reaction[(k + 2) % 3] - arm[(k + 2) % 3] * reaction[(k + 1) % 3]
        for k in range(3)
    )
    expected = (0, length * (stretch - 1), 0, *reaction, *moment)
    observed = tuple(c["value"] for row in record["observations"] for c in row["components"])
    if observed != expected:
        raise ValueError("observation mismatch")
    return {
        "traction_Pa": str(traction),
        "force_N": str(force),
        "mass_kg": str(area * length * density),
        "observations": list(map(str, expected)),
    }


def write(path, data):
    path.write_bytes((json.dumps(data, separators=(",", ":"), allow_nan=False)).encode())


def generate(inputs: Path, output: Path) -> None:
    for route, digest in SIGNATURES.items():
        path = inputs / route / "case.json"
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != digest:
            raise ValueError(f"unknown R-05 Case bytes: {path}")
        case = json.loads(raw, parse_float=F)
        if case["units"] != {"length": "m", "mass": "kg", "time": "s", "angle": "rad"}:
            raise ValueError("only the original SI Cases are supported")
        rows, reference = [], []
        values = {}
        for pointer, dims, value in quantities(case):
            rows.append({"path": pointer, "dimension": list(dims)})
            values[pointer] = value
            reference.append({"path": pointer, "exact": str(value), **rounded_projection(value)})
        count = 275 if route == "gmsh" else 273
        if len(rows) != count or len(values) != count:
            raise ValueError((route, len(rows), len(values)))
        directory = output / route
        directory.mkdir(parents=True, exist_ok=False)
        identity = {"source_byte_count": len(raw), "source_sha256": digest}
        write(
            directory / "catalog.json",
            {"schema": "uvlas.si-catalog/1", **identity, "quantities": rows},
        )
        write(
            directory / "requirements.json",
            {
                "schema": "uvlas.si-requirements/1",
                **identity,
                "quantities": [{**row, **POLICY} for row in rows],
            },
        )
        write(
            directory / "oracle.json",
            {
                **identity,
                **physics(case, values, path.with_name("observations.json")),
                "quantities": reference,
            },
        )
        print(route, len(rows), len(raw), Counter(r["words"] for r in reference))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    generate(args.input, args.output)
