"""Independent rational first-order BDF2 system for two axial members."""

from fractions import Fraction as Q


def solve(rows: list[list[Q]]) -> list[Q]:
    """Gauss-Jordan elimination on the augmented system."""
    for i, row in enumerate(rows):
        rows[i] = [x / row[i] for x in row]
        for j, other in enumerate(rows):
            if j != i:
                rows[j] = [x - other[i] * y for x, y in zip(other, rows[i], strict=True)]
    return [row[-1] for row in rows]


h = Q(1, 512)
# Integral of N_i N_j on each half. Density 23/10, area 1/50.
m = Q(23, 10) * Q(1, 50) * Q(1, 2) / 6
k = 1_000_000 * Q(1, 50) / Q(1, 2)
force = Q(2)
zero = Q(0)
a = solve([[4 * m, m, zero], [m, 2 * m, force]])
older = [zero, zero, -h * a[0], -h * a[1]]
current = [zero] * 4
print(*current, *a, m * a[0])
for _ in range(2):
    # Solve both position and speed. Do not condense the kinematic rows.
    rhs = [4 * x - y for x, y in zip(current, older, strict=True)]
    older, current = current, solve(
        [
            [Q(3), zero, -2 * h, zero, rhs[0]],
            [zero, Q(3), zero, -2 * h, rhs[1]],
            [4 * h * k, -2 * h * k, 12 * m, 3 * m, m * (4 * rhs[2] + rhs[3])],
            [-2 * h * k, 2 * h * k, 3 * m, 6 * m, 2 * h * force + m * (rhs[2] + 2 * rhs[3])],
        ]
    )
    x, y, v, w = current
    a = solve([[4 * m, m, k * (y - 2 * x)], [m, 2 * m, force - k * (y - x)]])
    assert 2 * h * a[0] == 3 * v - rhs[2]
    assert 2 * h * a[1] == 3 * w - rhs[3]
    print(*current, *a, m * a[0] - k * x)
