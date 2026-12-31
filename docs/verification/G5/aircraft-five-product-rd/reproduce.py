"""Check cardinal interpolation and first derivatives against monomials."""

import json

import numpy as np
from cardinal_basis import cardinal
from numpy.polynomial.legendre import leggauss


def check(degree):
    nodes = np.arange(degree + 1) / degree
    x = np.r_[nodes, (leggauss(16)[0] + 1) / 2, (leggauss(18)[0] + 1) / 2]
    b, d = cardinal(degree, tuple(x))
    results = []
    for k in range(degree + 1):
        expected = k * x ** (k - 1) if k else np.zeros_like(x)
        v = abs(b @ (nodes**k) - x**k).max()
        diff = abs(d @ (nodes**k) - expected).max()
        assert v <= 1e-12 and diff <= 1e-11
        results.append([v, diff])
    mutation = abs(np.delete(b, degree // 2, axis=1).sum(axis=1) - 1).max()
    assert mutation > 1e-12
    return {"degree": degree, "points": len(x), "errors": results, "mutation": mutation}


if __name__ == "__main__":
    print(json.dumps([check(4), check(6)], indent=2, allow_nan=False))
