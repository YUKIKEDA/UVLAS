"""R14. Integer determinants first, area denominator second. No product imports."""

from fractions import Fraction as Q
from itertools import combinations
from math import gcd, lcm


def limited(lines, bits, area_bits, edges, interrupt=None):
    # Coefficients are primitive integers. Two products and a difference.
    if 2 * max(abs(v).bit_length() for row in lines for v in row) + 1 > bits:
        raise OverflowError("intersection")
    limit = (1 << area_bits) - 1
    common = 1
    points = set()
    for pos, ((a, b, c), (d, e, f)) in enumerate(combinations(lines, 2)):
        if pos == interrupt:
            raise InterruptedError
        x, y, z = b * f - e * c, c * d - f * a, a * e - b * d
        if z < 0:
            x, y, z = -x, -y, -z
        if z == 0 or not (0 <= x <= z and 0 <= y <= z):
            continue
        denominator = z // gcd(x, y, z)
        factor = denominator // gcd(common, denominator)
        if common > limit // factor:
            raise OverflowError("lcm")
        common *= factor
        if common > limit // (2 * edges) // common:
            raise OverflowError("area")
        points.add((Q(x, z), Q(y, z)))
    return points, common


def oracle(lines):
    # Eliminate y by matching two affine functions, handling verticals separately.
    result = set()
    for p, q in combinations(lines, 2):
        if not p[1]:
            p, q = q, p
        if not p[1]:
            continue
        m, k = Q(-p[0], p[1]), Q(-p[2], p[1])
        if q[0] + q[1] * m == 0:
            continue
        x = -(q[2] + q[1] * k) / (q[0] + q[1] * m)
        y = m * x + k
        if 0 <= x <= 1 and 0 <= y <= 1:
            result.add((x, y))
    return result, lcm(*(v.denominator for pair in result for v in pair))


base = ((1, 0, 0), (1, 0, -1), (0, 1, 0), (0, 1, -1), (1, -1, 0), (2, 0, -1), (0, 2, -1))
primes = (101, 103, 107, 109, 113, 127, 131, 137)
for n in (0, 2, 4, 8):
    lines = base + tuple((p, 0, -1) for p in primes[:n])
    edges = 2 * (52 + n) ** 2
    answer = oracle(lines)
    width = 2 * max(abs(x).bit_length() for row in lines for x in row) + 1
    area = (2 * edges * answer[1] ** 2).bit_length()
    assert limited(lines, width, area, edges) == answer
    for w, t, reason in [
        (width - 1, area, "intersection"),
        (width, area - 1, "area"),
        (width, 1, "lcm"),
    ]:
        try:
            limited(lines, w, t, edges)
        except OverflowError as error:
            if reason == "lcm":
                assert str(error) in ("area", "lcm")
            else:
                assert str(error) == reason
        else:
            raise AssertionError("short bound was accepted")
    try:
        limited(lines, width, area, edges, 10)
    except InterruptedError:
        pass
    else:
        raise AssertionError("cancellation was ignored")
    assert limited(tuple(reversed(lines)), width, area, edges) == answer
    print(n, len(answer[0]), answer[1], width, area)

# Force the LCM guard before any area multiplication.
try:
    limited(((101, 0, -1), (0, 1, 0)), 15, 6, 8)
except OverflowError as error:
    assert str(error) == "lcm"
else:
    raise AssertionError("unbounded LCM")
