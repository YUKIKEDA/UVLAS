"""R11. Exact intersections and polygon prefixes for the unit R-05 chart."""

import json
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from pathlib import Path


def point(pair):
    return tuple(Q(int(p["numerator"]), int(p["denominator"])) for p in pair)


def line(p, q):
    x, y = p
    u, v = q
    coeff = (y - v, u - x, x * v - y * u)
    scale = next(a for a in coeff if a)
    return tuple(a / scale for a in coeff)


def cycle(v):
    return zip(v, v[1:] + v[:1], strict=True)


def intersection(left, right):
    a, b, c = left
    d, e, f = right
    det = a * e - b * d
    if det:
        return ((b * f - c * e) / det, (c * d - a * f) / det)
    return None


def split(poly, cut):
    a, b, c = cut
    pieces = []
    for sign in (1, -1):
        out = []
        for p, q in cycle(poly):
            x, y = (sign * (a * s + b * t + c) for s, t in (p, q))
            if x >= 0:
                out.append(p)
            if x * y < 0:
                out.append(tuple(s + x * (t - s) / (x - y) for s, t in zip(p, q, strict=True)))
        if len(out) >= 3:
            pieces.append(out)
    return pieces


def check(chart, tilt):
    boundary = list(map(point, chart["domain"]))
    assert boundary == [(0, 0), (1, 0), (1, 1), (0, 1)] and chart["n"] == 1
    verts = list(map(point, chart["thickness"]["vertices"]))
    edges = list(cycle(boundary))
    for tri in chart["thickness"]["triangles"]:
        edges.extend(cycle([verts[i] for i in tri]))
    for name in chart["boundaries"]:
        path = list(map(point, name["vertices"]))
        edges.extend(zip(path, path[1:]))
    if tilt:
        edges.append(((Q(0), Q(1, 5)), (Q(1), Q(2, 3))))
    assert len(edges) == 14 + int(tilt)
    lines = {line(*edge) for edge in edges}
    for x, y in [p for e in edges for p in e] + [(Q(1, 2), Q(1, 2))]:
        lines.update(((Q(1), Q(0), -x), (Q(0), Q(1), -y)))
    vertices = {
        p
        for a, b in combinations(lines, 2)
        if (p := intersection(a, b)) is not None and all(0 <= q <= 1 for q in p)
    }
    D = lcm(*(q.denominator for p in vertices for q in p))
    pieces = [boundary]
    for cut in sorted(lines):
        pieces = [child for poly in pieces for child in split(poly, cut)]
    total = Q(0)
    largest = 1
    for poly in pieces:
        assert set(poly) <= vertices
        area2 = Q(0)
        for (x, y), (u, v) in cycle(poly):
            area2 += x * v - y * u
            assert (D * D) % area2.denominator == 0
            largest = max(largest, area2.denominator)
        assert area2 > 0
        total += area2 / 2
        assert (2 * D * D) % total.denominator == 0
    assert total == 1
    if tilt:
        assert (Q(3, 8), Q(3, 8)) in vertices and 30 % 8 != 0
    else:
        assert (len(vertices), len(pieces), D) == (9, 6, 2)
    count = sum(map(len, pieces))
    limit = 2 * (52 + 5 * int(tilt)) ** 2
    assert count <= limit
    print(
        "tilted" if tilt else "base",
        len(lines),
        len(vertices),
        len(pieces),
        count,
        D,
        largest,
        (2 * limit * D * D).bit_length(),
        total,
    )


if __name__ == "__main__":
    fixture = (
        Path(__file__).resolve().parents[4]
        / "tests/io/fixtures/r05-dead-traction-v1/parametric/case.json"
    )
    data = json.loads(fixture.read_bytes())["model"]["geometry"][0]
    for tilted in (False, True):
        check(data, tilted)
