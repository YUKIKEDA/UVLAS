"""Unpartitioned A5 mid-surface and solid reference using material tangents."""

import json

from wing_mass import D, L, cross, dot, point, rule, skin


def reference(n):
    quad = list(rule(n))
    area = D(0)
    for t, w in quad:
        y = L * t
        chord = D(".4") - y / 6
        for u, v in quad:
            _, a, b, _ = point(u * chord, y, 0)
            normal = cross(a, b)
            area += w * v * L * chord * dot(normal, normal).sqrt()
    return area, skin(quad, False)[0]


if __name__ == "__main__":
    a, b = reference(16), reference(20)
    assert all(abs(x - y) <= D("1e-12") * abs(y) for x, y in zip(a, b, strict=True))
    print(json.dumps({"16": list(map(str, a)), "20": list(map(str, b))}, indent=2))
