"""Time per-point material work after F,W have been prepared, using S11 witnesses."""

import json
import math
import statistics
import sys
import time
from fractions import Fraction as Q
from pathlib import Path

sys.set_int_max_str_digits(300000)


def down(x):
    return math.nextafter(x, -math.inf)


def up(x):
    return math.nextafter(x, math.inf)


class Box:
    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi
        if not math.isfinite(lo) or not math.isfinite(hi) or lo > hi:
            raise ArithmeticError

    def __add__(self, b):
        return Box(down(self.lo + b.lo), up(self.hi + b.hi))

    def __mul__(self, b):
        v = self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi
        return Box(down(min(v)), up(max(v)))

    def radius(self, x):
        return up(max(abs(self.lo - x), abs(self.hi - x)))


def evaluate(f, w, const):
    zero, minus, young, half = const
    s = []
    d = []
    for i in range(3):
        value = f[i] * f[1] + f[3 + i] * f[4] + f[6 + i] * f[7]
        s.append((value + (minus if i == 1 else zero)) * young * half)
        d.append((f[3 + i] * half + (f[4] * half if i == 1 else zero)) * young * half)

    def prod(i, v):
        return f[3 * i] * v[0] + f[3 * i + 1] * v[1] + f[3 * i + 2] * v[2]

    r = [prod(i, s) * w * half for i in range(3)]
    k = [(prod(i, d) + (half * s[1] if i == 1 else zero)) * w * half for i in range(3)]
    return r, k


def bounds(a, w):
    def enclose(x):
        return Box(down(x), up(x))

    rn, kn = evaluate(a, w, floats)
    ri, ki = evaluate([enclose(x) for x in a], enclose(w), boxes)
    return (rn, kn), tuple(
        max(box.radius(x) for box, x in zip(row, vals, strict=True))
        for row, vals in ((ri, rn), (ki, kn))
    )


def benchmark(func, n):
    func()
    runs = []
    for _ in range(7):
        t = time.process_time_ns()
        for _ in range(n):
            func()
        runs.append((time.process_time_ns() - t) / n)
    return {"n": n, "ns": runs, "median_ns": statistics.median(runs)}


def accept(pair, limit):
    return all(
        math.isfinite(x) and 0 <= x <= b and math.isfinite(b)
        for x, b in zip(pair, limit, strict=True)
    )


def choose(f, w, a, y, limit):
    try:
        value, radius = bounds(a, y)
        if accept(radius, limit):
            return "binary64", value
    except ArithmeticError:
        pass
    return "rational", evaluate(f, w, rationals)


def measure(record):
    f = list(map(Q, record["F"]))
    w = Q(record["point"]["w"])
    a = list(map(float, f))
    y = float(w)
    ref = evaluate(f, w, rationals)
    assert ref == (list(map(Q, record["force_N"])), list(map(Q, record["tangent_N_m"])))
    approx = evaluate(a, y, floats)
    center, guard = bounds(a, y)
    assert center == approx
    error = [
        max(abs(Q(x) - z) for x, z in zip(v, r, strict=True))
        for v, r in zip(approx, ref, strict=True)
    ]
    assert accept(error, guard)
    assert accept(guard, guard)
    assert choose(f, w, a, y, guard) == ("binary64", approx)
    assert choose(f, w, a, y, [0, 0]) == ("rational", ref)
    assert choose(f, w, [math.inf] + a[1:], y, guard) == ("rational", ref)
    # A grossly underestimated bound must not pass independently checked exact errors.
    assert not accept(error, [0, 0])
    for i in range(2):
        limit = list(guard)
        limit[i] = down(limit[i])
        assert not accept(guard, limit)
        assert choose(f, w, a, y, limit) == ("rational", ref)
        limit[i] = up(guard[i])
        assert accept(guard, limit)
        assert choose(f, w, a, y, limit) == ("binary64", approx)
    assert not accept([math.inf, 0], guard)
    assert not accept([math.nan, 0], guard)
    return {
        "state": record["state"],
        "absolute_error": list(map(float, error)),
        "bound": guard,
        "fp64": benchmark(lambda: evaluate(a, y, floats), 5000),
        "checked": benchmark(lambda: choose(f, w, a, y, guard), 500),
        "fallback": benchmark(lambda: choose(f, w, a, y, (0, 0)), 3),
        "rational": benchmark(lambda: evaluate(f, w, rationals), 3),
    }


rationals = list(map(Q, [0, -1, 200000000000, "1/2"]))
floats = list(map(float, rationals))
boxes = [Box(x, x) for x in floats]
source = (
    Path(sys.argv[1])
    if len(sys.argv) > 1
    else Path(__file__).resolve().parent.parent / "r05-point/result.json"
)
cases = json.loads(source.read_bytes())
results = [measure(r) for r in cases]
for row in results:
    print(
        row["state"],
        row["absolute_error"],
        row["bound"],
        [row[k]["median_ns"] for k in ("fp64", "checked", "rational", "fallback")],
    )
Path("guard.json").write_text(json.dumps(results, indent=2) + "\n")
