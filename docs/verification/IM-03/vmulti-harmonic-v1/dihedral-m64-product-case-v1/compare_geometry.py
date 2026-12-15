#!/usr/bin/env python3
"""Check exact Case geometry against the physical and stored ideal grids."""
from argparse import ArgumentParser
from decimal import Decimal
from fractions import Fraction
from hashlib import sha256
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import json

from flint import arb


def module(path, name):
    spec = spec_from_file_location(name, path)
    value = module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def exact(value):
    return arb(value.numerator) / value.denominator


def enclosing(values, counterpart, measure):
    for case_row, other in zip(values, counterpart, strict=True):
        for axis, (case, expected) in enumerate(zip(case_row, other, strict=True)):
            measure[axis] = max(measure[axis], abs(exact(case) - expected).upper())


def verify(ref, case, m, n, frozen, phase):
    ideal = []
    for tail in (False, True):
        vertices, collocation, _ = frozen.wing(m, n, 5, tail=tail)
        ideal_v, ideal_q = phase.wing(m, n, tail)
        if not tail:
            slope = (5 * phase.PI / 180).tan()
            shift = lambda p: (p[0], p[1], p[2] + abs(p[1]) * slope)
            ideal_v = [[shift(p) for p in row] for row in ideal_v]
            ideal_q = [shift(p) for p in ideal_q]
        ideal.append((vertices, collocation.reshape(m, n, 3), ideal_v,
                      [ideal_q[i*n:(i+1)*n] for i in range(m)]))

    measured = {}
    previous = {}
    for side, surface in enumerate(case["model"]["aero_surfaces"]):
        vertices, collocation, ideal_v, ideal_q = ideal[side // 2]
        geometry = case["model"]["geometry"][side]
        boundaries = [ref.chart_polygon(row["vertices"]) for row in geometry["boundaries"]]
        knots = ref.pair_by_chart(boundaries[0], boundaries[1])
        chord, span = (tuple(map(Fraction, surface[name])) for name in ("chord", "span"))
        if side % 2 and (previous["chord"] != chord or
                         any(a + b != 1 for a, b in zip(previous["span"], reversed(span), strict=True))):
            raise ValueError("Non-mirrored Case station")
        previous = {"chord": chord, "span": span}
        if len(chord) != m + 1 or len(span) != n // 2 + 1:
            raise ValueError("Case station count changed")
        ring = [(3*a+b)/4 for a,b in zip(chord[:-1],chord[1:])] + [Fraction(1)]
        query = [(a+3*b)/4 for a,b in zip(chord[:-1],chord[1:])]
        centre = [(a+b)/2 for a,b in zip(span[:-1],span[1:])]
        first = side % 2 * (n // 2)
        measured[str(side+1)] = {}
        for name, xs, ys, stored, mathematical in (
            ("bound_vertices", ring, span, vertices, ideal_v),
            ("collocations", query, centre, collocation, ideal_q),
            ("wake_terminal", [Fraction(1)], span,
             [vertices[-1] + [128, 0, 0]],
             [[(x + 128, y, z) for x, y, z in ideal_v[-1]]]),
        ):
            b64, real = [arb(0)] * 3, [arb(0)] * 3
            for i, x in enumerate(xs):
                points = [ref.graph_position(geometry, ref.point_at(knots, x, y)) for y in ys]
                expected = [ref.frozen_position(side, 5, x, y) for y in ys]
                if points != expected:
                    raise ValueError("Case graph does not follow the independent wing plane")
                if name == "wake_terminal":
                    points = [(x + 128, y, z) for x, y, z in points]
                enclosing(points, ([arb(float(v)) for v in p]
                                   for p in stored[i][first:first+len(ys)]), b64)
                enclosing(points, mathematical[i][first:first+len(ys)], real)
            measured[str(side+1)][name] = {
                "count": len(xs) * len(ys),
                "stored_numpy_max_xyz_m": [str(x) for x in b64],
                "mathematical_ideal_max_xyz_m": [str(x) for x in real],
            }
    return measured


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("case", type=Path)
    parser.add_argument("--m", type=int, default=64)
    parser.add_argument("--n", type=int, default=128)
    args = parser.parse_args()
    base = args.repo / "docs/verification/IM-03"
    wing = module(base / "wing-edge-pairing/reference.py", "wing")
    aero = base / "vmulti-harmonic-v1"
    frozen = module(aero / "reference.py", "frozen")
    phase = module(aero / "continuous-age-phase-pilot-v1/certify_phase.py", "phase")
    raw = args.case.read_bytes()
    case = json.loads(raw, parse_float=Decimal)
    print(json.dumps({
        "case_sha256": sha256(raw).hexdigest(),
        "case": [5, args.m, args.n],
        "surface": verify(wing, case, args.m, args.n, frozen, phase),
    }, indent=2))


if __name__ == "__main__":
    main()
