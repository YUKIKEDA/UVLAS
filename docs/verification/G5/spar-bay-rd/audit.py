"""Check the converted polynomial coefficients on every constraint row."""

import json
import math
import sys

import numpy as np
from jets import kernel
from scipy.sparse import coo_matrix


def sparse(path):
    i, j, x = np.loadtxt(path).T
    return coo_matrix((x, (i, j)), shape=(324, 196608)).tocsr()


def coefficients(cell, table):
    indices, terms, a = table[cell]
    arr = np.zeros((3, 32, 32, 324))
    arr.reshape(3072, 324)[np.ix_(terms, indices)] = a
    return arr


def check(path1, path2):
    a, b = sparse(path1), sparse(path2)
    _, table = kernel(path1)
    root = interface = bond = 0.0

    def maximum(x):
        return float(np.max(abs(x)))

    for p in range(4):
        for i in range(4):
            poly = coefficients((p, i, 0), table)
            root = max(
                root, maximum(np.sum(poly[:, :, ::2], axis=2) - np.sum(poly[:, :, 1::2], axis=2))
            )
            if p < 2:
                x, y, z = coefficients((p, 3 if p == 0 else 0, i), table)
                bond = max(bond, maximum(x + z / 45000), maximum(y))
            if p == 3:
                continue
            left = coefficients((p, 3, i), table)
            right = coefficients((p + 1, 0, i), table)
            delta = right[:, 1::2].sum(axis=1) - right[:, ::2].sum(axis=1)
            first = 1 - (2 * i + 1) / 32
            for k in range(32):
                for j in range(k + 1):
                    delta[:, j:] += left[:, k, : 32 - j] * (
                        math.comb(k, j) * first ** (k - j) * (-1 / 32) ** j
                    )
            interface = max(interface, maximum(delta))
    return {
        "coefficient_change": float(abs(a - b).max()),
        "root": root,
        "bond": bond,
        "interface": interface,
    }


if __name__ == "__main__":
    print(json.dumps(check(*sys.argv[1:]), indent=2, allow_nan=False))
