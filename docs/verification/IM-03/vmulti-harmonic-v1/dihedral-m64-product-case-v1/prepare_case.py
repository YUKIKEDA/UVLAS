#!/usr/bin/env python3
"""Reconstruct 5-degree two-wing Case inputs with an exact span reflection."""
from argparse import ArgumentParser
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import math

import numpy as np

TEMPLATE_SHA = "a96dddf14e8e3bc54beffe9f05b26df570e773682837b3d4c9990b17186e3819"


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def dyadic_decimal(value):
    with localcontext() as context:
        context.prec = 200
        token = Decimal(value.numerator) / Decimal(value.denominator)
    if Fraction(token) != value:
        raise ValueError("Inexact station encoding")
    return token


def encode(value):
    if isinstance(value, Decimal):
        return format(value, "f")
    if isinstance(value, list):
        return "[" + ",".join(map(encode, value)) + "]"
    if isinstance(value, dict):
        return "{" + ",".join(json.dumps(k) + ":" + encode(v) for k, v in value.items()) + "}"
    return json.dumps(value, ensure_ascii=True, separators=(",", ":"))


def cosine_grid(count):
    return (1 - np.cos(np.linspace(0.0, math.pi, count + 1))) / 2


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--m", type=int, default=64)
    parser.add_argument("--n", type=int, default=128)
    args = parser.parse_args()
    if np.__version__ != "2.3.5" or args.m < 2 or args.n < 4 or args.n % 2:
        raise ValueError("Require NumPy 2.3.5 and positive chord/even span counts")
    template = args.repo / "tests/aero/fixtures/wing-edge-pairing-v1/d5-m2-n8.json"
    if digest(template) != TEMPLATE_SHA:
        raise ValueError("Frozen template changed")

    case = json.loads(template.read_bytes(), parse_float=Decimal)
    m, n = args.m, args.n
    chord = list(map(Fraction, cosine_grid(m)))
    half64 = cosine_grid(n // 2)
    starboard = list(map(Fraction, half64))
    port = [1 - q for q in reversed(starboard)]
    if (any(not a < b for nodes in (chord, port, starboard) for a, b in zip(nodes[:-1], nodes[1:]))
            or any(nodes[0] != 0 or nodes[-1] != 1 for nodes in (chord, port, starboard))):
        raise ValueError("Invalid station order")
    numeric_left = list(map(Fraction, half64 - 1))
    exact_left = [q - 1 for q in port]
    left_delta = [a - b for a, b in zip(exact_left, numeric_left, strict=True)]
    for row, surface in enumerate(case["model"]["aero_surfaces"]):
        surface["chord"] = list(map(dyadic_decimal, chord))
        surface["span"] = list(map(dyadic_decimal, (port, starboard)[row % 2]))

    args.out.mkdir(parents=True, exist_ok=True)
    case_path = args.out / f"d5-m{m}-n{n}-mirror.json"
    case_path.write_text(encode(case) + "\n", encoding="ascii")
    saved = json.loads(case_path.read_bytes(), parse_float=Decimal)
    for l, r in zip(saved["model"]["aero_surfaces"][::2], saved["model"]["aero_surfaces"][1::2],
                    strict=True):
        if any(Fraction(a) + Fraction(b) != 1
               for a, b in zip(l["span"], reversed(r["span"]), strict=True)):
            raise ValueError("JSON did not preserve the reflected stations")
    data = {
        "case": [5, m, n],
        "numpy": np.__version__,
        "template_sha256": TEMPLATE_SHA,
        "case_sha256": digest(case_path),
        "chord_changed": 0,
        "starboard_stations_changed": 0,
        "port_stations_changed": sum(q != 0 for q in left_delta),
        "port_chart_maximum_delta_exact": str(max(map(abs, left_delta))),
        "port_signed_delta_exact": list(map(str, left_delta)),
        "core_m": "0.00001",
        "wake_metres": "128",
        "convection_metres_per_second": "20",
        "retention_seconds": "6.4",
    }
    (args.out / "construction.json").write_text(json.dumps(data, indent=2) + "\n", encoding="ascii")


if __name__ == "__main__":
    main()
