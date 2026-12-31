"""Recover multiple known right-hand sides, including a transpose solve."""

import sys

import numpy as np
from batch import REAL, solve


def check():
    r = np.triu(np.sin(np.arange(9 * 9).reshape(9, 9)).astype(REAL)) + 4 * np.eye(9, dtype=REAL)
    for width in (1, 67, 83, 302):
        data = np.cos(np.arange(width * 9).reshape(9, width)).astype(REAL)
        for flag in (False, True):
            rhs = (r.T if flag else r) @ data
            error = np.max(abs(solve(r, rhs, transpose=flag) - data))
            assert error < 1e-16
    print(sys.float_info.mant_dig, np.finfo(REAL).nmant + 1)


if __name__ == "__main__":
    check()
