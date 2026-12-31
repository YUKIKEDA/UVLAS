"""Independent check of one exported G4 speed and its 2 x 2 candidate group.

Run with Python 3.11+ and the coarse, fine and bounded-pairs JSON files.
The export supplies the displacement and consistent mass action, not a new
assembly. The comparison neither selects a mode nor bounds discretization error.
"""

import argparse
import json
import math
import sys
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction as Q
from pathlib import Path


def require(ok, label):
    if not ok:
        raise ValueError(label)


def read_json(path):
    return json.loads(Path(path).read_bytes())


def dec(x):
    return D(x.numerator) / D(x.denominator)


def atan(x):
    # Two half angles put the series inside [-sqrt(2)+1,sqrt(2)-1].
    for _ in range(2):
        x /= 1 + (1 + x * x).sqrt()
    term = result = x
    for k in range(1, 300):
        term *= -x * x
        result += term / (2 * k + 1)
    return 4 * result


def arg(z, pi):
    x, y = map(dec, z)
    if not x:
        require(y != 0, "zero multiplier")
        return pi / 2 if y > 0 else -pi / 2
    return atan(y / x) + (0 if x > 0 else (pi if y >= 0 else -pi))


def rates(zc, zf, step, pi):
    c, f = arg(zc, pi), arg(zf, pi)
    turns = min((-1, 0, 1), key=lambda t: abs(2 * f - c - 2 * t * pi))
    delta = 2 * f - c - 2 * turns * pi
    require(abs(delta) < pi - D("1e-170"), "ambiguous refinement phase")
    coarse = dec(energy(zc)).ln() / (2 * step)
    fine = dec(energy(zf)).ln() / step
    hz = abs(c + 2 * turns * pi) / (2 * pi * step)
    fine_hz = abs(f) / (pi * step)
    return (
        turns,
        {
            "coarse_hz": hz,
            "fine_hz": fine_hz,
            "delta_rad_s": delta / step,
            "growth_difference": fine - coarse,
        },
        {"coarse_growth": coarse, "fine_growth": fine, "delta_hz": fine_hz - hz},
    )


def gram(x, y):
    return [[sum(a * b for a, b in zip(u, v, strict=True)) for v in y[2:]] for u in x[:2]]


def det(a):
    return a[0][0] * a[1][1] - a[0][1] * a[1][0]


def inv(a):
    det_a = det(a)
    require(a[1][0] == a[0][1] and a[0][0] > 0 and det_a > 0, "nonpositive Gram")
    return [[a[1][1] / det_a, -a[0][1] / det_a], [-a[1][0] / det_a, a[0][0] / det_a]]


def mm(a, b):
    return [
        [sum(x * y for x, y in zip(row, col, strict=True)) for col in zip(*b, strict=True)]
        for row in a
    ]


def principal_angle(x, y):
    # For a conjugate pair, real and imaginary columns span the same
    # complex subspace. Squared cosines are eigenvalues of the 2x2 map.
    a, b, c = gram(x, x), gram(y, y), gram(x, y)
    require(gram(y, x) == [list(row) for row in zip(*c, strict=True)], "mass asymmetry")
    projection = mm(mm(gram(y, x), inv(a)), c)
    # For the 1 radian limit sin(1) >= 1-1/6. Verify a sufficient
    # condition exactly, independent of the decimal angle estimate.
    margin = [[projection[i][j] - Q(11, 36) * b[i][j] for j in range(2)] for i in range(2)]
    require(margin[0][0] > 0 and det(margin) > 0, "cannot verify angle below 1 rad")
    m = mm(inv(b), projection)
    tr = m[0][0] + m[1][1]
    lower = (dec(tr) - dec(tr * tr - 4 * det(m)).sqrt()) / 2
    return atan(((1 - lower) / lower).sqrt())


def bits(x):
    return max(x.numerator.bit_length(), x.denominator.bit_length())


def widen(x, y):
    return (x - y, x + y)


def mul(a, b):
    v = [x * y for x in a for y in b]
    return (min(v), max(v))


def add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def sub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def dot(a, b):
    return add(mul(a[0], b[0]), mul(a[1], b[1])), sub(mul(a[0], b[1]), mul(a[1], b[0]))


def sq(a):
    return (0 if a[0] <= 0 <= a[1] else min(x * x for x in a), max(x * x for x in a))


def norm(a):
    return add(sq(a[0]), sq(a[1]))


def loads(m):
    def read(t):
        a, b, w, k, p, s = t
        require(min(w, p, s) >= 0 and isinstance(k, int) and abs(k) <= 32768, "load width")
        u = Q(2) ** k
        return widen((Q(a) + Q(b)) * u, Q(w) * u + Q(p) + Q(s))

    return list(zip(*[[read(t) for t in row] for row in m["loads"]], strict=True))


def amplitudes(r):
    return [[Q(v) for row in f for v in row] for f in r["fields"]]


def prod(a, b):
    x = y = Q(0)
    h = 0
    for ar, ai, br, bi in zip(a[0], a[1], b[2], b[3], strict=True):
        x += ar * br + ai * bi
        y += ar * bi - ai * br
        h = max(h, bits(x), bits(y))
    return x, y, h


def z(r):
    a, b, c, d = map(Q, r["z"])
    return a + b, c + d


def energy(u):
    a, b = u
    return a * a + b * b


def channel(left, right, offset, overlap):
    na = nb = real = imag = (Q(0), Q(0))
    for t, w in zip(left[offset : offset + 3], right[offset : offset + 3], strict=True):
        na = add(na, norm(t))
        nb = add(nb, norm(w))
        u, v = dot(t, w)
        real, imag = add(real, u), add(imag, v)
    num = norm((real, imag))
    den = mul(na, nb)
    square = energy(overlap)
    require(min(num[0], den[0], square) > 0, "missing transfer")
    mac = num[0] / den[1], min(Q(1), num[1] / den[0])
    x, y = (q / square for q in overlap)
    rx, ix = dot(((x, x), (y, y)), (real, imag))
    # An independent bound on numerator and denominator before reduction.
    t = math.lcm(*(q.denominator for q in overlap))
    a, b = (int(q * t) for q in overlap)
    scale = math.lcm(*(q.denominator for q in (*real, *imag)))
    peak = max(abs(int(q * scale)) for q in (*real, *imag))
    bound = max(scale * (a * a + b * b), peak * t * (abs(a) + abs(b))).bit_length()
    return {"mac": mac, "real": rx, "imag": ix}, bound


def checked_fields(roots, origin):
    require(len(roots) == 2, "expected conjugate pair")
    for root in roots:
        stamp = root["stamp"]
        require(root["origins"] == [origin, origin], "moment origin")
        key = root["keys"][0]
        require(
            root["keys"] == [key, key] and [key[0], key[4], key[1]] == stamp[:3],
            "endpoint key",
        )
        require(
            len(root["loads"]) == 2 and all(len(row) == 6 for row in root["loads"]),
            "load shape",
        )
        fields = root["fields"]
        require(
            len(fields) == 4 and all(len(row) == 3 for f in fields for row in f),
            "field shape",
        )
        require(len({len(f) for f in fields}) == 1 and fields[0], "field size")
    a, b = map(z, roots)
    require(a[1] != 0 and b == (a[0], -a[1]), "conjugate multipliers")
    x, y = map(amplitudes, roots)
    for k in range(4):
        require(
            all(s == (-1) ** k * t for s, t in zip(x[k], y[k], strict=True)),
            "conjugate fields",
        )
    return x, y


def compute(coarse, fine):
    require(coarse["environment"] == fine["environment"], "environment")
    require((coarse["step"], fine["step"]) in (("1/4", "1/8"), ("1/8", "1/16")), "steps")
    require(
        all(
            s["mac"] == "0" and s["angle"] == "1" and len(s["points"]) == s["generation"]
            for s in (coarse, fine)
        ),
        "policy",
    )
    left, right = (s["points"][-1] for s in (coarse, fine))
    require(
        all(left[k] == right[k] for k in ("attempt", "parent", "speed", "branch")),
        "trial",
    )
    return compare_fields(left, right, dec(Q(coarse["step"])), refinement=True)


def compare_fields(left, right, step, *, refinement):
    c, f = left["roots"], right["roots"]
    origin = c[0]["origins"][0]
    af, bf = checked_fields(c, origin), checked_fields(f, origin)
    pairs = {}
    summary = {"speed": left["speed"], "pairs": []}
    with localcontext() as ctx:
        ctx.prec = 200
        pi = 16 * atan(D(1) / 5) - 4 * atan(D(1) / 239)
        summary["angle_rad"] = float(principal_angle(af[0], bf[0]))
        for i, u in enumerate(c):
            for j, v in enumerate(f):
                x, y, h = prod(af[i], bf[j])
                r, s, k = prod(bf[j], af[i])
                require(r == x and s == -y, "non-Hermitian mass product")
                num = x * x + y * y
                den = prod(af[i], af[i])[0] * prod(bf[j], bf[j])[0]
                require(0 <= num <= den and den > 0, "invalid displacement MAC")
                ar, ai = z(u)
                br, bi = z(v)
                a = ar * br + ai * bi
                b = ar * bi - ai * br
                overlap = a * x - b * y, a * y + b * x
                if refinement:
                    turns, intervals, extra = rates(z(u), z(v), step, pi)
                else:
                    turns, intervals, extra = None, {}, {}
                record = {
                    "indices": [i, j],
                    "turns": turns,
                    "displacement_mac": float(num / den),
                }
                record.update({name: float(q) for name, q in (intervals | extra).items()})
                widths = {
                    "dot": max(h, k),
                    "mac_squared": max(bits(num), bits(den)),
                    "overlap": max(map(bits, overlap)),
                    "overlap_squared": bits(energy(overlap)),
                }
                channels = {}
                for name, offset in [("force", 0), ("moment", 3)]:
                    values, bound = channel(loads(u), loads(v), offset, overlap)
                    channels[name] = values
                    record[name + "_mac"] = list(map(float, values["mac"]))
                    widths[name + "_mac"] = max(map(bits, values["mac"]))
                    widths[name + "_transfer"] = max(map(bits, (*values["real"], *values["imag"])))
                    widths[name + "_common_bound"] = bound
                record["bits"] = widths
                summary["pairs"].append(record)
                pairs[i, j] = (turns, intervals, channels)
    return summary, pairs


def verify(expected, result, *, refinement=True):
    summary, pairs = expected
    require(summary["speed"] == result["speed"], "speed")
    require(len(result["groups"]) == 1, "group count")
    g = result["groups"][0]
    first, second = ("coarse", "fine") if refinement else ("parent", "current")
    require(
        g[first] == g[second] == [0, 1] and g["angle"] == "within",
        "displacement group",
    )
    seen = set()
    for row in g["pairs"]:
        index = tuple(row["indices"])
        require(index in pairs and index not in seen, "pair index")
        seen.add(index)
        turns, intervals, channels = pairs[index]
        if refinement:
            require(row["turns"] == turns, "turns")
        for name, value in intervals.items():
            low, high = map(Q, row[name])
            require(low <= Q(value) <= high, (index, name))
        for name, expected_channel in channels.items():
            for key, val in expected_channel.items():
                require(tuple(map(Q, row[name][key])) == val, (index, name, key))
    require(seen == set(pairs), "missing pair")
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("coarse", "fine", "bounded"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    # 32768-bit integers require up to 9865 decimal digits per word.
    sys.set_int_max_str_digits(11000)
    expected = compute(read_json(args.coarse), read_json(args.fine))
    print(json.dumps(verify(expected, read_json(args.bounded)), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
