"""Independent exact torsion equations for two members and three schedule choices."""

from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as Q

getcontext().prec = 35
h = Q(1, 512)
mass = Q("2.3") * Q("0.02") * (Q("0.1") ** 2 + Q("0.2") ** 2) / 12 / 2 / 6
k = Q("4.573633542401426e-5") * Q(1000000) / Q("2.6") * 2
load = Q(1, 20)


def accel(x, y, moment):
    b = k * (y - 2 * x)
    c = moment - k * (y - x)
    return (2 * b - c) / (7 * mass), (4 * c - b) / (7 * mass)


def advance(old, dt, restart, moment):
    x, y, u, v, a, b = old
    # 3*z_new = rhs + 2*dt*dz_new. Chart change retains the real zero state.
    rhs = [
        3 * z + dt * rate if restart else 4 * z for z, rate in zip(old[:4], old[2:], strict=True)
    ]
    r, s, t, w = rhs
    matrix = [
        [3, 0, -2 * dt, 0, r],
        [0, 3, 0, -2 * dt, s],
        [4 * dt * k, -2 * dt * k, 12 * mass, 3 * mass, mass * (4 * t + w)],
        [-2 * dt * k, 2 * dt * k, 3 * mass, 6 * mass, mass * (t + 2 * w) + 2 * dt * moment],
    ]
    for i, row in enumerate(matrix):
        matrix[i] = [Q(value) / row[i] for value in row]
        for j, other in enumerate(matrix):
            if i != j:
                matrix[j] = [a - other[i] * b for a, b in zip(other, matrix[i], strict=True)]
    x, y, u, v = [row[-1] for row in matrix]
    a, b = accel(x, y, moment)
    assert (3 * u - t, 3 * v - w) == (2 * dt * a, 2 * dt * b)
    return x, y, u, v, a, b


initial = (Q(0),) * 4 + accel(0, 0, load)
first = advance(initial, h, True, load)
for state in (
    initial,
    first,
    advance(first, h / 2, True, load),
    advance(first, h, True, 3 * load),
    advance(first, h, False, load),
):
    reaction = mass * state[4] - k * state[0]
    print(*(D(v.numerator) / D(v.denominator) for v in (*state, reaction)))
