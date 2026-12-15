"""Compare the first R-05 volume by exact polynomial moments and interval quadrature."""

import csv
import hashlib
import json
import math
import sys
import time
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

sys.set_int_max_str_digits(300000)
root = Path(__file__).resolve().parents[1] / "r05-point"
origin = (0, 0, 0)


def load(name, digest):
    data = (root / name).read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    return data.decode("ascii")


def read():
    for line in load(
        "gradients.txt", "f93be51acee950d1368bd99cd673b9910b89d5b0a5d76878356496cc39122509"
    ).splitlines():
        a = line.split()
        if a[0] == "V":
            assert a[2:5] == ["0", "0", "1"]
            terms = {}
            state = a[1]
            jac = Q(a[5])
        elif a[0] == "T":
            key = tuple(map(int, a[1:4]))
            assert key not in terms and len(a) == 13
            terms[key] = tuple(map(Q, a[4:]))
        else:
            assert a == ["END"]
            yield state, terms, jac


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


def moments(terms, jac):
    # F=P/D. Use integer coefficients throughout; integrate u^i v^j d^k
    # on the triangle times [0,1] with a common moment denominator M.
    D = math.lcm(*(q.denominator for row in terms.values() for q in row))
    f = [{} for _ in range(9)]
    for key, row in terms.items():
        for p, q in zip(f, row, strict=True):
            if q:
                p[key] = q.numerator * (D // q.denominator)
    g = [defaultdict(int) for _ in range(3)]
    h = [defaultdict(int) for _ in range(3)]
    for i in range(3):
        for j in range(3):
            for a, x in f[3 * j + i].items():
                for b, y in f[3 * j + 1].items():
                    g[i][plus(a, b)] += x * y
        h[i].update(f[3 + i])
    g[1][origin] -= D * D
    for key, value in f[4].items():
        h[1][key] += value
    max_degree = 3 * max(i + j for i, j, k in terms)
    max_depth = 3 * max(k for i, j, k in terms)
    M = math.factorial(max_degree + 2) * math.lcm(*range(1, max_depth + 2))
    table = {
        (i, j, k): M
        * math.factorial(i)
        * math.factorial(j)
        // (math.factorial(i + j + 2) * (k + 1))
        for i in range(max_degree + 1)
        for j in range(max_degree - i + 1)
        for k in range(max_depth + 1)
    }

    def pair(p, q):
        return sum(x * sum(y * table[plus(i, j)] for j, y in q.items()) for i, x in p.items())

    out = []
    for field, den in ((g, 4 * D**3), (h, 8 * D**2)):
        for r in range(3):
            value = sum(pair(f[3 * r + i], field[i]) for i in range(3))
            if field is h and r == 1:
                value += sum(v * table[k] for k, v in g[1].items())
            out.append(jac * Q(200000000000 * value, M * den))
    return out


def axis(nodes):
    xs = [Q(n, 2**24) for n in nodes]
    weights = []
    for i, xi in enumerate(xs):
        poly = [Q(1)]
        for j, xj in enumerate(xs):
            if i != j:
                poly = [
                    (a - xj * b) / (xi - xj) for a, b in zip([0, *poly], [*poly, 0], strict=True)
                ]
        weights.append(sum(c / (k + 1) for k, c in enumerate(poly)))
    assert min(weights) > 0
    for k in range(len(xs)):
        assert sum(w * x**k for w, x in zip(weights, xs, strict=True)) == Q(1, k + 1)
    return list(zip(xs, weights, strict=True))


def down(x):
    return math.nextafter(x, -math.inf)


def up(x):
    return math.nextafter(x, math.inf)


class Box:
    __slots__ = ("c", "hi", "lo")

    def __init__(self, lo, c, hi):
        if not -math.inf < lo <= c <= hi < math.inf:
            raise ArithmeticError
        self.lo, self.c, self.hi = lo, c, hi

    def __add__(a, b):
        return Box(down(a.lo + b.lo), a.c + b.c, up(a.hi + b.hi))

    def __mul__(a, b):
        v = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return Box(down(min(v)), a.c * b.c, up(max(v)))

    def radius(self):
        return up(max(self.hi - self.c, self.c - self.lo))


def box(x):
    v = float(x)
    if x == v:
        return Box(v, v, v)
    assert down(v) <= x <= up(v)
    return Box(down(v), v, up(v))


zero, one, minus, half, E = map(box, [0, 1, -1, Q(1, 2), 200000000000])


def powers(x, n):
    p = [one]
    for _ in range(n):
        p.append(p[-1] * x)
    return p


def work(f, w):
    s = []
    ds = []
    for i in range(3):
        v = f[i] * f[1] + f[3 + i] * f[4] + f[6 + i] * f[7]
        s.append((v + (minus if i == 1 else zero)) * E * half)
        ds.append((f[3 + i] * half + (half * f[4] if i == 1 else zero)) * E * half)

    def dot(r, x):
        return f[3 * r] * x[0] + f[3 * r + 1] * x[1] + f[3 * r + 2] * x[2]

    return [dot(r, s) * w * half for r in range(3)] + [
        (dot(r, ds) + (half * s[1] if r == 1 else zero)) * w * half for r in range(3)
    ]


def rule(terms, jac, axes):
    nu, nv, nz = map(max, zip(*terms, strict=True))
    assert (
        3 * max(i + j for i, j, k in terms) + 1 < len(axes[0])
        and 3 * nv < len(axes[1])
        and 3 * nz < len(axes[2])
    )
    coeff = [
        (i, j, k, [(r, box(q)) for r, q in enumerate(row) if q]) for (i, j, k), row in terms.items()
    ]
    depths = [(powers(box(z), nz), box(w)) for z, w in axes[2]]
    rows = []
    for (a, p), (b, q) in product(*axes[:2]):
        u = powers(box(a), nu)
        v = powers(box((1 - a) * b), nv)
        weight = box(jac * p * q * (1 - a))
        groups = [[zero] * 9 for _ in range(nz + 1)]
        for i, j, k, values in coeff:
            xy = u[i] * v[j]
            for r, c in values:
                groups[k][r] = groups[k][r] + xy * c
        for z, w in depths:
            f = list(groups[0])
            for k in range(1, nz + 1):
                for r in range(9):
                    f[r] = f[r] + groups[k][r] * z[k]
            rows.append(work(f, weight * w))
    assert len(rows) == 12654
    sums = []
    for column in zip(*rows, strict=True):
        level = list(column)
        while len(level) > 1:
            level = [a + b for a, b in zip(level[::2], level[1::2], strict=False)] + (
                level[-1:] if len(level) % 2 else []
            )
        sums.append(level[0])
    return sums, [
        (max(x.radius() for x in row[:3]), max(x.radius() for x in row[3:])) for row in rows
    ]


def main():
    nodes = json.loads(
        load("nodes.json", "f8835b4bcd363b1e9f9813a8435d9c1cf05568f552afc3b38aea2d49681b5525")
    )
    axes = [axis(nodes[k]) for k in ("37", "36", "8")]
    timings = []
    result = {}
    for state, terms, jac in read():
        for repeat in range(3):
            start = time.thread_time_ns()
            ref = moments(terms, jac)
            mid = time.thread_time_ns()
            total, bounds = rule(terms, jac, axes)
            stop = time.thread_time_ns()
            timings.append([state, repeat, mid - start, stop - mid])
            print(timings[-1], flush=True)
            assert all(a.lo <= r <= a.hi for a, r in zip(total, ref, strict=True))
            if state == "0":
                assert ref == [0, 0, 0, 0, 63500000, 0]
            row = {
                "reference": list(map(str, ref)),
                "sum": [[x.lo, x.c, x.hi] for x in total],
                "error": [float(abs(Q(x.c) - r)) for x, r in zip(total, ref, strict=True)],
                "radius": [x.radius() for x in total],
                "retry_count": {
                    str(b): sum(f > b or k > b for f, k in bounds)
                    for b in (0, 1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6)
                },
            }
            previous = result.setdefault(state, row)
            assert previous == row
        print(row["retry_count"], row["radius"], flush=True)
    assert set(result) == {"0", "1"}
    Path("volume.json").write_text(json.dumps(result, indent=2) + "\n")
    with Path("time.csv").open("w") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["state", "round", "moment_ns", "quadrature_ns"])
        writer.writerows(timings)


if __name__ == "__main__":
    main()
