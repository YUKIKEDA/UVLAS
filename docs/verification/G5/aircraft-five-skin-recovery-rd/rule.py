"""Run the original probes with the adopted degree-based integration pair."""

import inspect
import runpy
import sys

import aft
import cells
import pullback
import tail
from numpy.polynomial.legendre import leggauss


def select(n):
    assert n in (8, 16, 18)
    d = 7 if n == 8 else n - 9
    cells.N = n
    cells.X, cells.W = leggauss(n)
    tail.X, tail.W = cells.X, cells.W
    text = inspect.getsource(aft.coordinates)
    for before, after in [("/ 8, 8)", "/ 8, len(x))"), ("/ 2, 8)", "/ 2, len(x))")]:
        assert text.count(before) == 1
        text = text.replace(before, after)
    scope = dict(vars(aft))
    exec(text, scope)
    aft.coordinates = scope["coordinates"]

    def thickness(k):
        assert k == 3
        return leggauss(d)

    pullback.leggauss = thickness
    aft.MATERIAL.__globals__["leggauss"] = thickness


if __name__ == "__main__":
    _, n, script, *args = sys.argv
    select(int(n))
    sys.argv = [script, *args]
    runpy.run_path(script, run_name="__main__")
