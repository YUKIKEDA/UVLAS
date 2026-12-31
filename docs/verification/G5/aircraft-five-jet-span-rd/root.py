"""Restore the support switch throughout the entire first web panel."""

import os
import sys
from pathlib import Path
from unittest.mock import patch

import mixed
import numpy as np
import subcells
from domain import RADIUS, web_end
from scipy.optimize import brentq

OUT = Path(os.environ["JET_SPAN"]) / "root"
BASE = subcells.cuts
original = mixed.pieces
ROOT = brentq(lambda w: web_end(0.0, np.array([-RADIUS * w]))[0], -1.0, 1.0, xtol=1e-15)


def cuts(a, b, functions):
    knots = BASE(a, b, functions)
    if a < ROOT < b and min(abs(ROOT - w) for w in knots) > 1e-12:
        knots.append(ROOT)
    return sorted(knots)


def pieces(m, i, n):
    if i:
        yield from original(m, i, n)
        return
    with patch.object(subcells, "cuts", cuts):
        for data in original(m, i, n):
            assert not min(data[1]) < ROOT < max(data[1])
            yield data


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)

    with patch.object(mixed, "pieces", pieces), patch.object(mixed, "OUT", OUT):
        mixed.run(int(sys.argv[1]), False)
