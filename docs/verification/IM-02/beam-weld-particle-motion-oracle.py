"""Independent exact two-member axial solution with gravity and point inertia."""

from fractions import Fraction as Q


def solve(rows: list[list[Q]]) -> list[Q]:
    """Gauss-Jordan elimination on the augmented equations."""
    for i, row in enumerate(rows):
        rows[i] = [x / row[i] for x in row]
        for j, other in enumerate(rows):
            if j != i:
                rows[j] = [x - other[i] * y for x, y in zip(other, rows[i], strict=True)]
    return [row[-1] for row in rows]


h = Q(1, 512)
m = Q(23, 10) * Q(1, 50) * Q(1, 2) / 6
k = 1_000_000 * Q(1, 50) / Q(1, 2)
p, u, g = Q(1, 100), Q(1, 4), Q(2)
left = 2 * m + p * (1 - u) ** 2
right = 2 * m + p * u**2
b = m + p * u * (1 - u)
d = left + right
f0, f1, f2 = g * (left + b), g * (d + 2 * b), 2 + g * (right + b)
zero = Q(0)
a = solve([[d, b, f1], [b, right, f2]])
older = [zero, zero, -h * a[0], -h * a[1]]
current = [zero] * 4
print(*current, *a, b * a[0] - f0)
for _ in range(2):
    rhs = [4 * x - y for x, y in zip(current, older, strict=True)]
    older, current = current, solve(
        [
            [Q(3), zero, -2 * h, zero, rhs[0]],
            [zero, Q(3), zero, -2 * h, rhs[1]],
            [4 * h * k, -2 * h * k, 3 * d, 3 * b, 2 * h * f1 + d * rhs[2] + b * rhs[3]],
            [-2 * h * k, 2 * h * k, 3 * b, 3 * right, 2 * h * f2 + b * rhs[2] + right * rhs[3]],
        ]
    )
    x, y, v, w = current
    a = solve([[d, b, f1 + k * (y - 2 * x)], [b, right, f2 - k * (y - x)]])
    assert 2 * h * a[0] == 3 * v - rhs[2]
    assert 2 * h * a[1] == 3 * w - rhs[3]
    print(*current, *a, b * a[0] - k * x - f0)
