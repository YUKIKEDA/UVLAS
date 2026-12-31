"""Use cardinal products throughout construction and evaluation."""

import runpy
import sys
from functools import lru_cache

import mesh
import numpy as np
from rule import select


@lru_cache(maxsize=64)
def cardinal(n, x):
    u = np.asarray(x) * n
    out = []
    for i in range(n + 1):
        v = np.ones_like(u)
        d = np.zeros_like(u)
        for j in range(n + 1):
            if j != i:
                f = (u - j) / (i - j)
                d = d * f + v * (n / (i - j))
                v = v * f
        out.append((v, d))
    return np.stack(out, axis=-1)


if __name__ == "__main__":
    _, n, script, *args = sys.argv
    mesh.basis = cardinal
    for degree in (4, 6):
        a, b = cardinal(degree, tuple(np.arange(degree + 1) / degree))
        np.testing.assert_array_equal(a, np.eye(degree + 1))
        assert np.max(abs(b.sum(axis=1))) < 1e-12
    select(int(n))
    sys.argv = [script, *args]
    runpy.run_path(script, run_name="__main__")
