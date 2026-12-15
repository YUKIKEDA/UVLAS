"""S32. Enclose R-05 gradients, weights and material response at nine depths."""

import hashlib
import json
import math
import sys
from fractions import Fraction as Q
from pathlib import Path

sys.set_int_max_str_digits(300000)
ROOT = (
    Path(sys.argv[1])
    if len(sys.argv) > 1
    else Path(__file__).resolve().parent.parent / "r05-point"
)


def load(filename, sha):
    payload = (ROOT / filename).read_bytes()
    if hashlib.sha256(payload).hexdigest() != sha:
        raise ValueError(filename)
    return payload.decode("ascii")


def check(ok):
    if not ok:
        raise ValueError("failed depth comparison")


def down(x):
    return math.nextafter(x, -math.inf)


def up(x):
    return math.nextafter(x, math.inf)


class Interval:
    def __init__(self, c, lo, hi):
        if not -math.inf < lo <= c <= hi < math.inf:
            raise ArithmeticError
        self.c, self.lo, self.hi = c, lo, hi

    def __neg__(self):
        return Interval(-self.c, -self.hi, -self.lo)

    def __add__(self, b):
        return Interval(self.c + b.c, down(self.lo + b.lo), up(self.hi + b.hi))

    def __mul__(self, b):
        v = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return Interval(self.c * b.c, down(min(v)), up(max(v)))

    def contains(self, x):
        return self.lo <= x <= self.hi

    def radius(self):
        return up(max(self.c - self.lo, self.hi - self.c))


def box(q):
    c = float(q)
    if q == c:
        return Interval(c, c, c)
    b = Interval(c, down(c), up(c))
    check(b.contains(q))
    return b


one = box(1)
zero = box(0)
half = box(Q(1, 2))
young = box(200000000000)


def powers(x, n):
    p = [one]
    for _ in range(n):
        p.append(x * p[-1])
    return p


def integrate_cardinal(xs, i):
    # Integral of the Lagrange basis at xs[i], via its polynomial coefficients.
    a = [Q(1)]
    for j, x in enumerate(xs):
        if j != i:
            b = [Q()] * (len(a) + 1)
            for k, v in enumerate(a):
                b[k] -= x * v
                b[k + 1] += v
            a = [v / (xs[i] - x) for v in b]
    return sum(v / (k + 1) for k, v in enumerate(a))


def parse(text):
    for line in text.splitlines():
        fields = line.split()
        if fields[0] == "V":
            _, state, volume, triangle, layer, jac = fields
            check(
                (volume, triangle, layer) == ("0", "0", "1") and Q(jac) == Q(127, 50000)
            )
            terms = {}
        elif fields[0] == "T":
            key = tuple(map(int, fields[1:4]))
            check(key not in terms and len(fields) == 13 and 0 <= key[2] <= 2)
            terms[key] = tuple(map(Q, fields[4:]))
        else:
            check(fields == ["END"])
            yield state, Q(jac), terms


def exact_coeff(terms, a, b):
    # Keep the reference univariate and use Horner in depth.
    v = (1 - a) * b
    coeff = [[Q() for _ in range(9)] for _ in range(3)]
    for (i, j, k), values in terms.items():
        factor = a**i * v**j
        for r, value in enumerate(values):
            coeff[k][r] += value * factor
    return coeff


def exact_field(coeff, z):
    return [a + z * (b + z * c) for a, b, c in zip(*coeff, strict=True)]


def interval_field(terms, a, b, z, omit):
    u = box(a)
    v = (one + -u) * box(b)
    px = powers(u, max(i for i, j, k in terms))
    py = powers(v, max(j for i, j, k in terms))
    pz = powers(box(z), 2)
    f = [zero] * 9
    high = [zero] * 9
    for (i, j, k), values in terms.items():
        if omit and k == 2:
            continue
        scale = px[i] * py[j] * pz[k]
        for r, value in enumerate(values):
            if value:
                group = high if k == 2 else f
                group[r] = group[r] + box(value) * scale
    return [x + y for x, y in zip(f, high, strict=True)], high


def exact_work(f, w):
    # First and mixed variations of E*W*G:G/2. G=(F^T F-I)/2.
    def green(i, j):
        return (sum(f[3 * m + i] * f[3 * m + j] for m in range(3)) - int(i == j)) / 2

    def variation(i, j, r):
        return ((i == 1) * f[3 * r + j] + (j == 1) * f[3 * r + i]) / 4

    rwork = []
    kwork = []
    for r in range(3):
        force = Q()
        tangent = Q()
        for i in range(3):
            for j in range(3):
                g = green(i, j)
                dg = variation(i, j, r)
                force += g * dg
                tangent += variation(i, j, 1) * dg + g * Q(i == j == r == 1, 4)
        rwork.append(200000000000 * w * force)
        kwork.append(200000000000 * w * tangent)
    return rwork, kwork


def interval_work(f, w):
    # Direct first Piola column and its axial derivative.
    s = []
    ds = []
    for i in range(3):
        g = f[i] * f[1] + f[3 + i] * f[4] + f[6 + i] * f[7]
        s.append((g + (-one if i == 1 else zero)) * young * half)
        ds.append((f[3 + i] * half + (half * f[4] if i == 1 else zero)) * young * half)

    def dot(i, v):
        return f[3 * i] * v[0] + f[3 * i + 1] * v[1] + f[3 * i + 2] * v[2]

    return (
        [dot(i, s) * w * half for i in range(3)],
        [(dot(i, ds) + (half * s[1] if i == 1 else zero)) * w * half for i in range(3)],
    )


def compare(ref, bounds, mutated):
    pairs = list(zip(ref, bounds, strict=True))
    check(all(b.contains(v) and abs(Q(b.c) - v) <= b.radius() for v, b in pairs))
    return {
        "max_error": float(max(abs(Q(b.c) - v) for v, b in pairs)),
        "max_radius": max(b.radius() for b in bounds),
        "miss_if_omitted": [
            i
            for i, (v, b) in enumerate(zip(ref, mutated, strict=True))
            if not b.contains(v)
        ],
        "intervals": [[b.lo, b.c, b.hi] for b in bounds],
    }


nodes = json.loads(
    load(
        "nodes.json", "f8835b4bcd363b1e9f9813a8435d9c1cf05568f552afc3b38aea2d49681b5525"
    )
)
source = load(
    "gradients.txt", "f93be51acee950d1368bd99cd673b9910b89d5b0a5d76878356496cc39122509"
)
s11 = json.loads(
    load(
        "result.json",
        "8a5da6456268e8d641e86581b16d473c617e2afee3d324dd18bddd15bfe1f9ed",
    )
)
x, y, zs = [[Q(n, 2**24) for n in nodes[k]] for k in ("37", "36", "8")]
a, b = x[0], y[0]
p, q = integrate_cardinal(x, 0), integrate_cardinal(y, 0)
ws = [integrate_cardinal(zs, i) for i in range(9)]
check(all(w > 0 for w in ws))
for k in range(9):
    check(sum(t**k * w for t, w in zip(zs, ws, strict=True)) == Q(1, k + 1))

records = []
for (state, jac, terms), prior in zip(parse(source), s11, strict=True):
    check(state == prior["state"])
    coeff = exact_coeff(terms, a, b)
    rows = []
    for i, (z, h) in enumerate(zip(zs, ws, strict=True)):
        ref = exact_field(coeff, z)
        w = jac * (1 - a) * p * q * h
        force, tangent = exact_work(ref, w)
        if i == 0:
            check(ref == list(map(Q, prior["F"])) and w == Q(prior["point"]["w"]))
            check(force == list(map(Q, prior["force_N"])))
            check(tangent == list(map(Q, prior["tangent_N_m"])))
        ib = box(jac) * (one + -box(a)) * box(p) * box(q) * box(h)
        f, q_box = interval_field(terms, a, b, z, False)
        f_bad, q_bad = interval_field(terms, a, b, z, True)
        r, k = interval_work(f, ib)
        r_bad, k_bad = interval_work(f_bad, ib)
        row = {
            "depth": str(z),
            "F": compare(ref, f, f_bad),
            "W": compare([w], [ib], [ib]),
            "force_N": compare(force, r, r_bad),
            "tangent_N_m": compare(tangent, k, k_bad),
        }
        lowered = exact_field([coeff[0], coeff[1], [Q()] * 9], z)
        changed = [
            j for j, (u, v) in enumerate(zip(ref, lowered, strict=True)) if u != v
        ]
        check(bool(changed) == (state == "1"))
        row["exact_changed_F"] = changed
        q_exact = [c * z * z for c in coeff[2]]
        row["depth_quadratic"] = compare(q_exact, q_box, q_bad)
        check(row["depth_quadratic"]["miss_if_omitted"] == changed)
        check(
            all(
                not row[key]["miss_if_omitted"]
                for key in ["F", "force_N", "tangent_N_m"]
            )
        )
        if state == "1":
            check(changed == [4, 5, 7, 8])
            row["minimum_nonzero_term"] = float(min(abs(q_exact[i]) for i in changed))
            row["maximum_term"] = float(max(map(abs, q_exact)))
        rows.append(row)
    for key in ["F", "W", "force_N", "tangent_N_m", "depth_quadratic"]:
        print(
            state,
            key,
            max(r[key]["max_error"] for r in rows),
            max(r[key]["max_radius"] for r in rows),
            sum(len(r[key]["miss_if_omitted"]) for r in rows),
        )
    if state == "1":
        print(
            "trial range",
            min(r["minimum_nonzero_term"] for r in rows),
            max(r["maximum_term"] for r in rows),
        )
    records.append({"state": state, "rows": rows})
check(len(records) == 2)
Path("depth.json").write_text(json.dumps(records, indent=2) + "\n")
