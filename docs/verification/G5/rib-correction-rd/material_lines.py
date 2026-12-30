"""Finite changes of material positions, with complex perturbations of material lines."""

import numpy as np
from points import STEPS, extrapolate
from shape import D, chart, limits, top


def position(pts, pg, state):
    x, y, z = pts.T
    theta, alpha, beta = state[:3]
    left, right = limits(y)
    s = (x - left) / (right - left)
    height = top(x, y)[0]
    depth = height - z
    c, h = np.cos(theta), np.sin(theta)
    X = np.column_stack([x, c * y - h * height, h * y + c * height + alpha * (x - left)])
    arm = np.column_stack([0 * x, h * depth, -c * depth])
    rear = arm.copy()
    rear[:, 1] += beta * depth
    codes, q = pg
    values = q @ state[3:].reshape(224, 3)
    cell, u, v, w = chart(x, y, z)
    result = X + (1 - s[:, None]) * arm + s[:, None] * rear
    for i in range(16):
        slots = cell == i
        selected = codes // 1083 == i
        r = codes[selected] % 1083
        table = np.zeros((11, 11, 3, 3))
        table[r // 19 % 19, r % 19, r // 361] = values[selected]
        vec = np.polynomial.polynomial.polyval3d(u[slots], v[slots], w[slots], table).T
        result[slots] += (4 * (1 - s[slots]) * s[slots] * depth[slots] / D)[:, None] * vec
    return result


def compare(pts, vol, pg, state, direction):
    paths = {}
    energy = {}
    for j in STEPS:
        a = state + 0.0005 * j * direction
        paths[j] = position(pts, pg, a)
        axes = [position(pts + 1e-24j * u, pg, a).imag / 1e-24 for u in np.eye(3)]

        def dot(x, y):
            return np.sum(x * y, axis=1)

        norms = np.array([(dot(u, u) - 1) / 2 for u in axes])
        shear = sum(dot(axes[i], axes[(i + 1) % 3]) ** 2 for i in range(3))
        nu = 0.33
        energy[j] = vol @ (
            70e9
            / (2 * (1 + nu))
            * (np.sum(norms**2, axis=0) + shear / 2 + nu / (1 - 2 * nu) * norms.sum(axis=0) ** 2)
        )
    v = extrapolate(paths)[0]
    return np.array([2700 * (vol @ np.sum(v * v, axis=1)), *extrapolate(energy)])
