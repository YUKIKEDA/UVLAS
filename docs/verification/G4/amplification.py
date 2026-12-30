"""Exploratory three-equation comparison, independent of all solver code."""

from fractions import Fraction as Q
from itertools import product

N = range(3)
Vector = list[Q]
Matrix = list[Vector]


def p(k: int) -> Q:
    return Q(2) ** k


def words(x: Q, drop_low: bool = False) -> Q:
    hi = Q(float(x))
    lo = Q(float(x - hi))
    if hi + lo != x:
        raise ArithmeticError("fixture must fit two words")
    return hi if drop_low else hi + lo


def mv(a: Matrix, x: Vector) -> Vector:
    return [sum((row[k] * x[k] for k in N), Q()) for row in a]


def mm(a: Matrix, b: Matrix) -> Matrix:
    return [[sum((a[i][k] * b[k][j] for k in N), Q()) for j in N] for i in N]


def absolute(a: Matrix) -> Matrix:
    return [[abs(x) for x in row] for row in a]


D = [p(-10), p(1), p(-15)]
S = [p(6), p(0), p(-7)]
J = [[2, 1, 0], [-1, 2, 1], [1, -1, 2]]
ADJ = [[5, -2, 1], [3, 4, -2], [-1, 3, 5]]
# Use a two-word trial inverse; no exact-inverse assumption.
R = []
for i in N:
    row = []
    for j in N:
        value = ADJ[i][j] * D[i] / (13 * S[j])
        high = Q(float(value))
        row.append(high + Q(float(value - high)))
    R.append(row)

A = [[(J[i][j] + p(-63)) * S[i] / D[j] for j in N] for i in N]
C = [(J[i][0] + (i + 1) * p(-60)) * p(-40) * S[i] for i in N]
WIDTH = [p(-109) * s for s in S]


def comparison(w: Matrix, drop_low: bool = False) -> tuple[Q, Vector | None]:
    a = [[words(x, drop_low) for x in row] for row in A]
    c = [words(x, drop_low) for x in C]
    ra, rw = mm(R, a), mm(absolute(R), w)
    e = [
        [(abs(int(i == j) - ra[i][j]) + rw[i][j]) * D[j] / D[i] for j in N]
        for i in N
    ]
    q = max(sum(row, Q()) for row in e)
    if q >= 1:
        return q, None
    rc, radius = mv(R, c), mv(absolute(R), WIDTH)
    b = [(abs(rc[i]) + radius[i]) / D[i] for i in N]
    v = [max(b) / (1 - q)] * 3
    for _ in range(3):
        v = [x + y for x, y in zip(b, mv(e, v), strict=True)]
    if any(x + y > z for x, y, z in zip(b, mv(e, v), v, strict=True)):
        raise ArithmeticError("no componentwise enclosure")
    return q, [v[i] * D[i] for i in N]


def det(a: Matrix) -> Q:
    (x, y, z), (u, v, w), (l0, m, n) = a
    return x * (v * n - w * m) - y * (u * n - w * l0) + z * (u * m - v * l0)


def corners(w: Matrix) -> Vector:
    # Cramer's rule with the original inputs, including for the mutation.
    peak = [Q()] * 3
    for sign in product((-1, 1), repeat=12):
        a = [[A[i][j] + sign[3 * i + j] * w[i][j] for j in N] for i in N]
        c = [C[i] + sign[9 + i] * WIDTH[i] for i in N]
        denominator = det(a)
        x = []
        for k in N:
            replaced = [[c[i] if j == k else a[i][j] for j in N] for i in N]
            x.append(det(replaced) / denominator)
        if mv(a, x) != c:
            raise ArithmeticError("invalid reference solution")
        peak = [max(peak[i], abs(x[i])) for i in N]
    return peak


def run(k: int) -> None:
    w = [[p(k) * S[i] / D[j] for j in N] for i in N]
    q, bound = comparison(w)
    print(f"k={k} q={float(q):.12g}")
    if k == 0:
        if bound is not None:
            raise ArithmeticError("wide system should be unresolved")
        return
    peak = corners(w)
    if bound is None or any(peak[i] > bound[i] for i in N):
        raise ArithmeticError("missed a corner")
    for i in N:
        print(i, float(peak[i]), float(bound[i]), float(bound[i] / peak[i]))
    if k == -65:
        _, wrong = comparison(w, drop_low=True)
        if wrong is None or any(peak[i] <= wrong[i] for i in N):
            raise ArithmeticError("expected all three bounds to fail after truncation")
        print("discarded low words: 3 underestimates")


if __name__ == "__main__":
    for exponent in (-12, -65, 0):
        run(exponent)
