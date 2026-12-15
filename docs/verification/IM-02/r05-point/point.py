"""Reconstruct the first R-05 point using only a CLI measurement and the certified rule."""

import hashlib
import json
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.set_int_max_str_digits(300000)


def check(test):
    if not test:
        raise ValueError("invalid R-05 witness")


def line(nums):
    # Integrate the first Lagrange cardinal polynomial on the unit interval.
    x = [Q(n, 2**24) for n in nums]
    a = x[0]
    poly = [Q(1)]
    for node in x[1:]:
        new = [Q(0)] * (len(poly) + 1)
        for k, c in enumerate(poly):
            new[k] -= node * c
            new[k + 1] += c
        poly = [v / (a - node) for v in new]
    weight = sum(v / (k + 1) for k, v in enumerate(poly))
    check(weight > 0 and 0 < a < 1)
    return a, weight


def data():
    orig = Path("original.json").read_bytes()
    check(
        hashlib.sha256(orig).hexdigest()
        == "b8e1b07ab58e8e5d1cb1d0d1f075ae8b763382f56de79de67dc6a3a434b41f49"
    )
    before = json.loads(orig, parse_float=Q)
    payload = Path("input/case.json").read_bytes()
    after = json.loads(payload, parse_float=Q)
    before["resources"].update(maximum_memory_bytes=2**40, maximum_wall_seconds=7200)
    check(before == after)
    check(
        json.loads(Path("input/requirements.json").read_bytes())["source_sha256"]
        == hashlib.sha256(payload).hexdigest()
    )
    law = after["model"]["materials"][0]
    check(law["young"] == 200000000000 and law["poisson"] == 0)
    nodes = json.loads(Path("nodes.json").read_bytes())
    (a, p), (b, q), (d, r) = [line(nodes[str(i)]) for i in (37, 36, 8)]
    provided = [r.split() for r in Path("rule.txt").read_text().splitlines()]
    check(
        [(int(n), Q(x), Q(y)) for n, x, y in provided]
        == [(38, a, p), (37, b, q), (9, d, r)]
    )
    u, v = a, (1 - a) * b
    for ln in Path("gradients.txt").read_text().splitlines():
        if ln.startswith("V "):
            _, state, volume, triangle, layer, jac = ln.split()
            check(
                (volume, triangle, layer) == ("0", "0", "1") and Q(jac) == Q(127, 50000)
            )
            weight = Q(jac) * (1 - a) * p * q * r
            f = [Q()] * 9
            a64 = float(a)
            v64 = (1 - a64) * float(b)
            w64 = float(Q(jac)) * (1 - a64) * float(p) * float(q) * float(r)
            f64 = [0.0] * 9
        elif ln.startswith("T "):
            _, i, j, k, *values = ln.split()
            check(len(values) == 9)
            factor = u ** int(i) * v ** int(j) * d ** int(k)
            f = [x + factor * Q(y) for x, y in zip(f, values)]
            term = a64 ** int(i) * v64 ** int(j) * float(d) ** int(k)
            f64 = [x + term * float(Q(y)) for x, y in zip(f64, values)]
        elif ln == "END":
            yield (
                state,
                {
                    "u": u,
                    "v": v,
                    "d": d,
                    "w": weight,
                    "triangle": triangle,
                    "layer": layer,
                    "jac": jac,
                    "w64": w64,
                    "F64": f64,
                },
                f,
            )


if __name__ == "__main__":
    for n, g, f in data():
        print(
            n, {k: float(Q(v)) for k, v in g.items() if k != "F64"}, list(map(float, f))
        )
