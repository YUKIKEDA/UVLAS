"""Bound the complement using both shifted Schur complements and fixed geometry."""

import json
import os
from pathlib import Path
from unittest.mock import patch

import numpy as np
import screen
from schur import Shift

LIMIT = 9.98e-9


class Complement:
    def __init__(self, n):
        self.shifts = {sign: Shift(n, sign) for sign in (-1, 1)}

    def include(self, g, c):
        for shift in self.shifts.values():
            shift.include(g / LIMIT, c / LIMIT)

    def result(self, s):
        out = {sign: shift.result(s / LIMIT)[0] for sign, shift in self.shifts.items()}
        out["passed"] = all(value["schur_min"] > 0 for value in out.values())
        return out


def measure():
    with np.load(Path(os.environ["POWER"]) / "selected16.npz") as f:
        basis = f["basis"]
    original = screen.select
    classes = iter([screen.Bound, Complement])
    start = column = 0

    def choose(block):
        nonlocal start, column
        answer = original(block)
        if len(block) == 2624:
            reference = basis[-2624:, -67:]
        else:
            reference = basis[start : start + len(block), column : column + answer.shape[1]]
            column += answer.shape[1]
            start += len(block)
        assert np.array_equal(answer, reference)
        return answer

    def create(n):
        cls = next(classes)
        return cls(n)

    with patch.object(screen, "Bound", create), patch.object(screen, "select", choose):
        report = screen.screen()
    assert start == 17885 and column == 235
    return report


if __name__ == "__main__":
    print(json.dumps(measure(), indent=2, allow_nan=False))
