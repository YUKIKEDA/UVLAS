"""R15/R16. Exact retained values from the frozen nodes; no allocation inferred from bit length."""

import json
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

root = Path(__file__).parent
nodes = json.loads((root.parents[1] / "IM-02/r05-point/nodes.json").read_bytes())


def interpolate(row):
    xs = [Q(k, 2**24) for k in row]
    # Construct the nodal polynomial, then divide by each linear factor.
    polynomial = [Q(1)]
    for t in xs:
        polynomial = [a - t * b for a, b in zip([0] + polynomial, polynomial + [0], strict=True)]
    for t in xs:
        coeff = [polynomial[-1]]
        for c in reversed(polynomial[1:-1]):
            coeff.append(c + t * coeff[-1])
        assert polynomial[0] + t * coeff[-1] == 0
        num = sum(v / Q(i + 1) for i, v in enumerate(reversed(coeff)))
        den = sum(v * t**i for i, v in enumerate(reversed(coeff)))
        assert num / den > 0
        yield t, num / den


rules = [list(interpolate(nodes[key])) for key in ("37", "36", "8")]
assert all(sum(w for _, w in rule) == 1 for rule in rules)
nonzero = 0
widths = [0] * 4
count = 0
for (a, p), (b, q), (d, r) in product(*rules):
    count += 1
    for i, value in enumerate((a, (1 - a) * b, d, (1 - a) * p * q * r)):
        nonzero += int(value != 0)
        widths[i] = max(widths[i], value.numerator.bit_length(), value.denominator.bit_length())
assert widths == [25, 49, 25, 1819] and count == 12654
print("per volume", count, "bits", widths)
rows = (root / "shared.log").read_text().splitlines()
assert len(rows) == 33
for offset in (0, 11, 22):
    case = rows[offset]
    start, payload, storage, work, out, direct, value_size, storage_size, live = map(
        int, rows[offset + 1].split()[1:]
    )
    assert (payload, storage, work, out, direct, value_size, storage_size, live) == (
        29964672,
        3402544,
        768,
        704,
        1,
        72,
        64,
        417255,
    )
    slots = [list(map(int, s.split()[1:])) for s in rows[offset + 2 : offset + 6]]
    assert [row[1] for row in slots] == widths
    assert [row[2] for row in slots] == [0, 0, 0, 45828416]
    after = int(rows[offset + 6].split()[1])
    assert after - start == payload + storage_size * (163 + 8 * (2 * 38 + 2 * 38 * 37 + 4 * count))
    shared = payload // 8 + storage_size * (163 + 2 * 38 + 2 * 38 * 37 + 4 * count)
    assert rows[offset + 7 : offset + 11] == [
        f"MATCH {8 * count} {shared}",
        "STOP short 7180208",
        "STOP cancel 3760752",
        f"MATCH {8 * count} {shared}",
    ]
    print(
        case,
        after - start,
        shared,
        "released",
        after - start - shared,
        "margin before sums",
        2**26 - start - shared,
    )
    # R17. A contiguous owned result must retain every nonzero scalar at once.
    assert nonzero == 4 * count
    minimum = start + payload + 8 * nonzero * storage_size
    assert 2**26 < minimum <= after
    print(case, "owned minimum", minimum, "shortfall", minimum - 2**26)
