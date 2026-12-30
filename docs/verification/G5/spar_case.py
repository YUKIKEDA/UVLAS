"""FD-04/05 input for the 16-element A5-04 reference beam."""

import hashlib
import itertools
import json
import re
import sys
from decimal import Decimal as D
from pathlib import Path

from spar_mesh import atan, end, trig
from wing_mass import DEPTH, FRONT, WIDTH, L

LENGTH = (1, 0, 0, 0)
ANGLE = (0, 0, 0, 1)
NONE = (0, 0, 0, 0)


def torsion():
    # Euler transformation of the alternating zeta series.
    pi = D("3.14159265358979323846264338327950288419716939937510582097")
    values = [1 / D(i) ** 5 for i in range(1, 184)]
    eta = D(0)
    for k in range(1, 184):
        eta += values[0] / 2**k
        values = [a - b for a, b in itertools.pairwise(values)]
    total = eta * 31 / 30
    for j in range(1, 17, 2):
        total -= 2 / ((1 + (pi * j * DEPTH / WIDTH).exp()) * j**5)
    return DEPTH * WIDTH**3 / 3 * (1 - 192 * WIDTH / DEPTH / pi**5 * total)


def node(v):
    y, z, m = end(v)
    k = (1 + FRONT**2).sqrt()
    c, s = trig(atan(m))
    return {
        "origin": [D(".1") + FRONT * y, y, z],
        "rotation": [
            [FRONT * c / k, -1 / k, -FRONT * s / k],
            [c / k, FRONT / k, -s / k],
            [s, 0, c],
        ],
    }


def length(i):
    y, z, m = end(L * i / 16)
    v, w, n = end(L * (i + 1) / 16)
    angle = atan(n) - atan(m)
    return ((v - y) ** 2 * (1 + FRONT**2) + (w - z) ** 2).sqrt() * angle / (2 * trig(angle / 2)[1])


def generate(root):
    # A5-04 only: docs/requirements/practical-acceptance-web-trim.md.
    shear = [5 * WIDTH * DEPTH / 6] * 2
    case = json.loads((root / "wing.json").read_bytes())
    req = json.loads((root / "wing.si").read_bytes())
    fields = req["quantities"]

    def add(path, dim=NONE, n=1):
        for i in range(n):
            p = path if n == 1 else f"{path}/{i}"
            fields.append(dict(fields[0], path=p, dimension=dim))

    def frame(path):
        add(path + "/origin", LENGTH, 3)
        for i in range(3):
            add(f"{path}/rotation/{i}", NONE, 3)

    scales = case["numerics"]["scales"]
    scales[3]["constraint"]["orientation"] = {"kind": "values", "values": [1, 1, 1]}
    add("/numerics/scales/3/constraint/orientation/values", ANGLE, 3)
    for name, dim in [
        ("beam_translation", LENGTH),
        ("beam_rotation", ANGLE),
        ("structural_angular_velocity", (0, 0, -1, 1)),
        ("moment_balance", (2, 1, -2, 0)),
    ]:
        add(f"/numerics/scales/{len(scales)}/values", dim, 3)
        scales.append(
            {"kind": "uniform_components", "field": name, "targets": [], "values": [1, 1, 1]}
        )
    beams = case["model"]["beams"]
    section = {
        "kind": "rectangle",
        "sides": [WIDTH, DEPTH],
        "young": 70000000000,
        "poisson": 0.33,
        "density": 2700,
        "effective_shear": shear,
        "torsion": torsion(),
        "warping": "free",
    }
    for i in reversed(range(16)):
        p = f"/model/beams/{len(beams)}"
        beams.append(
            {
                "id": str(301 + i),
                "nodes": [node(L * i / 16), node(L * (i + 1) / 16)],
                "coordinate": {"kind": "arclength", "length": length(i)},
                "section": section,
                "initial_strain": [0] * 6,
                "residual_energy": 0,
                "viscosity": [[0] * 6 for _ in range(6)],
                "loads": [],
            }
        )
        for j in range(2):
            frame(f"{p}/nodes/{j}")
        add(p + "/coordinate/length", LENGTH)
        add(p + "/section/sides", LENGTH, 2)
        add(p + "/section/young", (-1, 1, -2, 0))
        add(p + "/section/poisson")
        add(p + "/section/density", (-3, 1, 0, 0))
        add(p + "/section/effective_shear", (2, 0, 0, 0), 2)
        add(p + "/section/torsion", (4, 0, 0, 0))
        add(p + "/residual_energy", (1, 1, -2, 0))
        for j in range(6):
            add(f"{p}/initial_strain/{j}", (-int(j >= 3), 0, 0, 0))
            for k in range(6):
                add(f"{p}/viscosity/{j}/{k}", (1 + (j >= 3) + (k >= 3), 1, -1, 0))
    joints = case["model"]["joints"]
    for j in reversed(range(15)):
        frame(f"/model/joints/{len(joints)}/relative")
        left, right = (301 + j, "end"), (302 + j, "start")
        if j % 2:
            left, right = right, left
        joints.append(
            {
                "kind": "weld",
                "id": str(501 + j),
                "first": {"kind": "beam", "id": str(left[0])},
                "second": {"kind": "beam", "id": str(right[0])},
                "first_end": left[1],
                "second_end": right[1],
                "relative": {"origin": [0, 0, 0], "rotation": [[1, 0, 0], [0, 1, 0], [0, 0, 1]]},
            }
        )

    def write(stem):
        text = json.dumps(case, default=lambda d: f"@{d:.48e}", separators=(",", ":"))
        raw = re.sub(r'"@(-?[0-9.]+e[+-][0-9]+)"', r"\1", text).encode()
        req.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
        (root / f"{stem}.json").write_bytes(raw)
        (root / f"{stem}.si").write_bytes(json.dumps(req, separators=(",", ":")).encode())

    write("spar")
    materials = case["model"]["materials"]
    path = f"/model/materials/{len(materials)}"
    materials.append(
        {
            "kind": "isotropic",
            "id": "2",
            "young": 70000000000,
            "poisson": 0.33,
            "density": 2700,
            "provenance": {
                "description": "A5-04 rear web and ribs",
                "references": [],
                "assumptions": [],
            },
            "applicability": {"kind": "unevaluated"},
        }
    )
    add(path + "/young", (-1, 1, -2, 0))
    add(path + "/poisson")
    add(path + "/density", (-3, 1, 0, 0))
    write("box")


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
