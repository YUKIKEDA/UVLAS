"""BDF2 solution and one-sided joint resultants for an axial force on member two."""

from fractions import Fraction as Q


def solve(rows: list[list[Q]]) -> list[Q]:
    """Gauss-Jordan elimination on the augmented system."""
    for i, row in enumerate(rows):
        rows[i] = [x / row[i] for x in row]
        for j, other in enumerate(rows):
            if j != i:
                rows[j] = [
                    x - other[i] * y for x, y in zip(other, rows[i], strict=True)
                ]
    return [row[-1] for row in rows]


h = Q(1, 512)
# Integral of N_i N_j on each half. Density 23/10, area 1/50.
m = Q(23, 10) * Q(1, 50) * Q(1, 2) / 6
k = 1_000_000 * Q(1, 50) / Q(1, 2)
force = Q(2)
zero = Q(0)
a = solve([[4 * m, m, force], [m, 2 * m, zero]])
older = [zero, zero, -h * a[0], -h * a[1]]
current = [zero] * 4


def observe(step, state, acceleration):
    x, y = state[:2]
    left = k * x
    right = k * (y - x)
    left_inertia = 2 * m * acceleration[0]
    right_inertia = m * (2 * acceleration[0] + acceleration[1])
    left_residual = left + left_inertia
    right_residual = -right + right_inertia - force
    jump = left - right
    assert left_residual + right_residual == 0
    assert jump + left_inertia + right_inertia == force
    assert left_residual != left and right_residual != right
    print(step, "state", *state, *acceleration, m * acceleration[0] - k * x)
    print(step, "cut_N", left, right, "inertia_N", left_inertia, right_inertia)
    print(step, "residual_N", left_residual, right_residual)
    print(step, "jump_N_Nm", jump, 0, 0, 0, 2 * jump, -jump)


observe(0, current, a)
for step in (1, 2):
    # Solve both position and speed. Do not condense the kinematic rows.
    rhs = [4 * x - y for x, y in zip(current, older, strict=True)]
    older, current = (
        current,
        solve(
            [
                [Q(3), zero, -2 * h, zero, rhs[0]],
                [zero, Q(3), zero, -2 * h, rhs[1]],
                [
                    4 * h * k,
                    -2 * h * k,
                    12 * m,
                    3 * m,
                    2 * h * force + m * (4 * rhs[2] + rhs[3]),
                ],
                [-2 * h * k, 2 * h * k, 3 * m, 6 * m, m * (rhs[2] + 2 * rhs[3])],
            ]
        ),
    )
    x, y, v, w = current
    a = solve([[4 * m, m, force + k * (y - 2 * x)], [m, 2 * m, -k * (y - x)]])
    assert 2 * h * a[0] == 3 * v - rhs[2]
    assert 2 * h * a[1] == 3 * w - rhs[3]
    observe(step, current, a)
