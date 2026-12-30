"""Bound the lift directly using the exact column scale ratios and a dyadic probe."""

import json
import sys
from fractions import Fraction

from probe import WORK

UNIT = 1 << 448


def columns(path):
    with path.open() as file:
        for line in file:
            values = iter(map(int, line.split()))
            yield dict(zip(values, values, strict=True))


def convert(v, n, d):
    return {i: ((x * n << 448) + d // 2) // d for i, x in v.items()}


def decompose(inputs):
    # This is volume.extract(...,448), retaining the triangular multipliers.
    prior = {}
    upper = []
    for raw in inputs:
        col = raw.copy()
        multipliers = {}
        for j, (key, previous) in enumerate(prior.items()):
            a = col.pop(key, 0)
            if a == 0:
                continue
            multipliers[j] = a
            for i, x in previous.items():
                if i != key:
                    y = col.get(i, 0) - ((a * x + UNIT // 2) >> 448)
                    if y:
                        col[i] = y
                    else:
                        col.pop(i, None)
        key = max(col, key=lambda k: abs(col[k]))
        pivot = col[key]
        multipliers[len(prior)] = pivot
        prior[key] = convert(col, 1, pivot)
        upper.append(multipliers)
    j = min(range(len(upper)), key=lambda i: abs(upper[i][i]))
    goal = list(prior.values())[j]
    weights = [0] * len(inputs)
    weights[j] = UNIT * UNIT
    for i in range(j, -1, -1):
        c = upper[i]
        weights[i] = (weights[i] + c[i] // 2) // c[i]
        for k, value in c.items():
            if k != i:
                weights[k] -= value * weights[i]
    return j, goal, weights


def apply(inputs, weights):
    image = {}
    slack = 0
    for col, x in zip(inputs, weights, strict=True):
        if x:
            for i, v in col.items():
                image[i] = image.get(i, 0) + x * v
            slack += abs(x) * len(col)
    return image, slack


def amplitude(image):
    return sum(map(abs, image.values()))


def run(base, i):
    vol = list(columns(WORK / f"{base}.bin-{i}.vol"))
    a = []
    v = []
    ratios = []
    start = (i // 5) * 1595 + (0 if i % 5 == 0 else 325 * (i % 5) - 30)
    with (WORK / f"{base}.bin-{i}.link").open() as stream:
        for line, trace in zip(stream, columns(WORK / f"{base}.bin-{i}.trace"), strict=True):
            _, index, n, d = map(int, line.split())
            if index >= 25520:
                assert base == "coupled" and i == 3
                source = {49152 + index - 25520: 1}
            else:
                assert 0 <= index - start < len(vol)
                source = vol[index - start]
            divisor = max(map(abs, trace.values()))
            ratios.append(Fraction(amplitude(source) * abs(n), amplitude(trace) * d))
            a.append(convert(trace, 1, divisor))
            v.append(convert(source, n, d * divisor))
    j, goal, weights = decompose(a)
    u, du = apply(a, weights)
    y, dy = apply(v, weights)
    na, nv = amplitude(u), amplitude(y)
    for k, x in goal.items():
        u[k] = u.get(k, 0) - x * UNIT
    error = Fraction(amplitude(u) + du, amplitude(goal) * UNIT)
    lower = max(*ratios, Fraction(nv - dy, na + du))
    inverse = max(1 / min(ratios), Fraction(na - du, nv + dy))
    result = {
        "raw": int(max(ratios) / min(ratios)),
        "lower": int(lower * inverse),
        "index": j,
        "error_bound": float(error),
        "weight_bits": max(map(abs, weights)).bit_length(),
    }
    print(base, i, *result.values(), flush=True)
    (WORK / f"{base}.bin-{i}.transfer.json").write_text(json.dumps(result, allow_nan=False))


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    base = sys.argv[1]
    for i in range(int(sys.argv[2]), 35 if base == "tail" else 80, int(sys.argv[3])):
        run(base, i)
