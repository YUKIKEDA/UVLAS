"""V02. Independent rational depth quadrature for the two measured gradients."""

from fractions import Fraction as Q
import json
from pathlib import Path

root = Path(__file__).parent
nodes = json.loads((root / "nodes.json").read_text())
a = Q(nodes["37"][0], 2**24)
b = (1 - a) * Q(nodes["36"][0], 2**24)


def weights(xs):
    # Solve integral(t**k) = sum(w_i*x_i**k) for k=0,...,8.
    rows = [[x**k for x in xs] + [Q(1, k + 1)] for k in range(9)]
    for i in range(9):
        scale = rows[i][i]
        pivot = [v / scale for v in rows[i]]
        for j, row in enumerate(rows):
            if j != i:
                rows[j] = [x - row[i] * y for x, y in zip(row, pivot, strict=True)]
        rows[i] = pivot
    return [r[-1] for r in rows]


def energy(t, polynomial):
    f = [sum(c * t**k for k, c in enumerate(terms)) for terms in polynomial]
    norm = Q()
    for i in range(3):
        for j in range(3):
            twice = sum(f[3 * r + i] * f[3 * r + j] for r in range(3)) - int(i == j)
            norm += twice**2
    return 200000000000 * norm / 8


def moment(rule, polynomial):
    return sum(w * energy(t, polynomial) for t, w in rule)


primary = [Q(x, 2**24) for x in nodes["8"]]
grid = [Q(i, 8) for i in range(9)]
rules = [list(zip(xs, weights(xs), strict=True)) for xs in (primary, grid)]
assert rules[0][0][1] == Q((root / "rule.txt").read_text().splitlines()[2].split()[2])
assert all(sum(w * t**8 for t, w in rule) == Q(1, 9) for rule in rules)
seen = []
for line in (root / "gradients.txt").read_text().splitlines():
    fields = line.split()
    if fields[0] == "V":
        state = fields[1]
        poly = [[Q() for _ in range(3)] for _ in range(9)]
    elif fields[0] == "T":
        i, j, k = map(int, fields[1:4])
        assert 0 <= k <= 2
        for coeff, x in zip(poly, fields[4:], strict=True):
            coeff[k] += a**i * b**j * Q(x)
    else:
        assert fields == ["END"]
        ref = moment(rules[1], poly)
        assert ref == moment(rules[0], poly)
        # Wrong thickness degree: replace each t^2 contribution by t.
        altered = [[p, q + r, Q()] for p, q, r in poly]
        delta = moment(rules[0], altered) - ref
        print(state, float(ref), float(delta))
        assert (ref == 0) == (state == "0")
        assert (delta != 0) == (state == "1")
        seen.append(state)
assert seen == ["0", "1"]

# A distinguishable manufactured signal, independent of roundoff in the measured trial.
example = [[Q(int(i % 4 == 0)), Q(), Q()] for i in range(9)]
example[4][2] = Q(1, 100)
linear = [[p, q + r, Q()] for p, q, r in example]
expected = Q(200000000000, 8) * (Q(4, 100**2 * 5) + Q(4, 100**3 * 7) + Q(1, 100**4 * 9))
for rule in rules:
    assert moment(rule, example) == expected
    assert abs(moment(rule, linear) - expected) > expected / 2
print("manufactured", float(expected), float(moment(rules[0], linear) - expected))
