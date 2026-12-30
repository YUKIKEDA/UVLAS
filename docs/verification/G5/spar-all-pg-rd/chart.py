"""Check the action pipeline with complex-step differentiation in the PG chart."""

import json
import sys
from pathlib import Path

import cells
import numpy as np
from geometry import initialize


def original(cell, data, s, t, d):
    row, p, i, j = cell
    k = float.fromhex("0x1.74b49cf3902d4p-2")
    sweep = k - 1 / 24
    c0 = 0.4 - 0.0125 * row
    c = c0 - 0.0125 * t
    a = (p * c + s * c0) / 4
    fx = 0.2 * (c - 2 * a)
    fy = 0.04 - k * fx - a / 30
    g = 1 + fx**2 + fy**2
    w = (c / 4 - a + 0.0005 * (-fx + sweep * fy) / np.sqrt(g)) / np.sqrt(1 + sweep**2)
    u, v = 8 * s - 2 * i - 1, 8 * t - 2 * j - 1
    z = (d - 0.5) / 75
    _, key, matrix = data
    weights = np.array([1, z / g**1.5, z * z / 2])[key // 1024]
    coeff = u ** (key // 32 % 32) * v ** (key % 32)
    return (weights * coeff) @ matrix, w


def check(row, p, i, j, data):
    t = (j + 0.3125) / 4
    upper = (i + 1) / 4 if i < 3 else 1 - t / (32 - row)
    s = i / 4 + 0.625 * (upper - i / 4)
    depth = [0.0, 0.37, 1.0]
    peak = np.zeros(4)
    for d in depth:
        value, width = original((row, p, i, j), data, s, t, d)
        g = initialize(np.array([row]), np.array([t]), np.array([width]))
        _, modes = cells.pg(g, p, i, j, data)
        modes = modes.reshape(3, 3, -1) / 0.001
        x, dt, dw = np.array([1, d, d * d]) @ modes
        dd = np.array([0, 1, 2 * d]) @ modes[0]
        errors = [np.max(abs(x - value))]
        h = 1e-20
        for delta, derivative in zip(1j * h * np.eye(3), (0, dt, dd), strict=True):
            y, w = original((row, p, i, j), data, *(np.array([s, t, d]) + delta))
            errors.append(np.max(abs(derivative + dw * w.imag / h - y.imag / h)))
        peak = np.maximum(peak, errors)
    return peak


def run(stream, rows=16):
    errors = []
    columns = 0
    for row in range(rows):
        for p in range(4):
            table = cells.panel(stream, cells.COUNTS[p])
            columns += len(np.unique(np.concatenate([v[0] for v in table.values()])))
            errors.extend(check(row, p, k // 4, k % 4, v) for k, v in table.items())
    peaks = np.max(errors, axis=0)
    return {
        "points": len(errors) * 3,
        "columns": columns,
        "maximum": peaks.tolist(),
        "verified": bool(columns == 20320 and np.max(peaks) <= 1e-9),
    }


if __name__ == "__main__":
    with Path(sys.argv[1]).open("rb") as stream:
        result = run(stream)
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["verified"])
