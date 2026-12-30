"""Root bay, with one fourth-order span interval of the whole-chord extension."""

import json

import numpy as np
from geometry import HALF, E, initialize
from motion import prepare
from scipy.linalg import cho_factor, cho_solve
from span import local
from variational import DEG, SIZE, bound, coefficients, extend, region, transverse


def locations(t, w):
    g = prepare(initialize(np.zeros(len(t), dtype=int), t, w))
    base, slope = extend(g)
    return g, base[:, :, :, 0], slope[:, :, :, 0]


def solve(order):
    n = 4 * SIZE
    full = np.zeros((n + 2, n + 2))
    for side in (-1, 0, 1):
        slots = coefficients(side)
        matrix = local(region(0, side, order), side, order[2])
        ids = np.r_[np.concatenate([j * SIZE + slots for j in range(4)]), n, n + 1]
        full[np.ix_(ids, ids)] += matrix[len(slots) :, len(slots) :]
    k = full[:n, :n]
    target = -full[:n, n:]
    scale = np.sqrt(k.diagonal())
    factor = cho_factor(k / np.outer(scale, scale))
    x = cho_solve(factor, target / scale[:, None]) / scale[:, None]
    residual = np.linalg.norm(k @ x - target, axis=0) / (
        1e-12 + 1e-7 * np.linalg.norm(target, axis=0)
    )
    y = np.concatenate([x, np.eye(2)])
    result = []
    for side in (1, -1):
        g, b, s = locations(np.array([1.0]), bound(np.array([0.075]), side)[0])
        units = transverse(g, side)[0][0] * 0.5 ** np.r_[1, 2, np.tile([0, 1, 2], DEG)]
        result.append(b[0] + HALF * s[0] + (np.kron(units, E) @ x[3 * SIZE + coefficients(side)]).T)
    return {
        "dofs": n,
        "residual": residual.tolist(),
        "tip": np.hstack(result).tolist(),
        "stiffness": np.diag(y.T @ full @ y).tolist(),
        "locked": np.diag(full[n:, n:]).tolist(),
    }


def run():
    t, w = np.meshgrid([0.5, 1.0], [-0.002, 0, 0.002], indexing="ij")
    return {
        "trace": locations(t.ravel(), w.ravel())[1].tolist(),
        "coarse": solve((8, 10, 2)),
        "fine": solve((10, 14, 3)),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
