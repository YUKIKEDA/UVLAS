"""Exact initial accelerations of four welded, straight rectangular members."""

from fractions import Fraction as Q

L = Q(1, 4)
h, b, density = Q(1, 10), Q(1, 5), Q(23, 10)
mass = density * b * h
weights = [mass] * 3 + [mass * d / 12 for d in (h * h + b * b, b * b, h * h)]
size = 30
matrix = [[Q(0)] * size for _ in range(size)]

# Shape functions are polynomials in station t. At rest, transverse translation
# includes L*t*(1-t)/2 times (omega_left - omega_right) cross the axial unit.
for element in range(4):
    for component, weight in enumerate(weights):
        shape = {}
        for side in (0, 1):
            base = 6 * (element + side)
            shape[base + component] = [1 - side, 2 * side - 1]
            if component in (1, 2):
                alpha = L * (1 - 2 * side) * (3 - 2 * component) / 2
                shape[base + 6 - component] = [0, alpha, -alpha]
        for i, left in shape.items():
            for j, right in shape.items():
                matrix[i][j] += (
                    L
                    * weight
                    * sum(
                        Q(u * v, a + b + 1) for a, u in enumerate(left) for b, v in enumerate(right)
                    )
                )

loads = [Q(0)] * size
loads[-6:] = [Q(2), Q(6), Q(-3), Q(1, 20), Q(0), Q(0)]
# Eliminate fixed rows, then use Gauss-Jordan elimination in rational arithmetic.
system = [[*row[6:], load] for row, load in zip(matrix[6:], loads[6:], strict=True)]
for i, pivot in enumerate(system):
    value = pivot[i]
    pivot[:] = [item / value for item in pivot]
    for j, row in enumerate(system):
        if j != i:
            row[:] = [x - row[i] * y for x, y in zip(row, pivot, strict=True)]

acceleration = [*([Q(0)] * 6), *(row[-1] for row in system)]
balance = [
    sum(x * y for x, y in zip(row, acceleration, strict=True)) - load
    for row, load in zip(matrix, loads, strict=True)
]
assert not any(balance[6:])
for row in range(0, size, 6):
    print(" ".join(map(str, acceleration[row : row + 6])))
print(" ".join(map(str, balance[:6])))
