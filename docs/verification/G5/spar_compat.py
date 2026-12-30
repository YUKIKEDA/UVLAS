"""Independence of twist traces via normalized derivatives, exact arithmetic."""

from fractions import Fraction as F
from math import prod


def determinant(matrix):
    det = F(1)
    for i, row in enumerate(matrix):
        pivot = row[i]
        if not pivot:
            # Leading minors are Vandermonde matrices in this test.
            return F(0)
        det *= pivot
        for other in matrix[i + 1 :]:
            factor = other[i] / pivot
            for j in range(i, len(row)):
                other[j] -= factor * row[j]
    return det


def check(rates):
    # Divide out the common nonzero section arm before differentiating.
    # Factor i**j out of the j-th derivative at zero.
    jets = [[k**j for k in rates] for j in range(len(rates))]
    return determinant(jets)


if __name__ == "__main__":
    for n in (2, 4, 8, 16):
        rates = [F(j, 64) for j in range(n)]
        det = check(rates)
        assert det == prod(a - b for i, a in enumerate(rates) for b in rates[:i])
        assert det != 0
        assert check([*rates[:-1], rates[0]]) == 0
        print(n, "independent rates, duplicate rejected")
