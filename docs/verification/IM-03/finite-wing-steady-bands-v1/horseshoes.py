"""Independent horseshoe influence and conservative band integration for two wings."""

import json
from itertools import pairwise
from math import cos, pi, sin, tan

import numpy as np
import rings


def grid(m, n, d):
    if m < 1 or n < 2 or n % 2 or d not in (0, 5):
        raise ValueError("Invalid test grid")
    # Set each half-wing's stations independently of the frozen ring lattice.
    half = [4 * sin(i * pi / n) ** 2 for i in range(n // 2 + 1)]
    y = np.array([*[-t for t in reversed(half[1:])], *half])
    z = abs(y) * tan(d * pi / 180)
    x = abs(y) * tan(35 * pi / 180)
    chords = 1.5 - 0.225 * abs(y)
    steps = [0.5 * (1 - cos(j * pi / m)) for j in range(m + 1)]
    surfaces = [x + u * chords for u in steps]
    left, right, probes, normal = [], [], [], []
    for start, end in pairwise(surfaces):
        edge = np.column_stack(((3 * start + end) / 4, y, z))
        source = np.column_stack(((start + 3 * end) / 4, y, z))
        left.append(edge[:-1])
        right.append(edge[1:])
        probes.append((source[:-1] + source[1:]) / 2)
        tilt = np.sign(y[:-1] + y[1:]) * d * pi / 180
        normal.append(np.column_stack((np.zeros(n), -np.sin(tilt), np.cos(tilt))))
    return tuple(np.vstack(items) for items in (left, right, probes, normal))


def leg(r, rho, core):
    x, y, z = r.transpose(2, 0, 1)
    norm2 = y * y + z * z + core * core
    denominator = np.where(x < 0, rho * (rho - x), norm2)
    scale = np.where(x < 0, 1.0, 1 + x / rho) / denominator
    return -z * scale, y * scale


def span(a, b, ra, rb, core):
    # Stable form of the oriented segment factor even for nearly opposite endpoint vectors.
    area = np.cross(a, b)
    dot = np.sum(a * b, axis=-1) + core * core
    product = ra * rb
    transverse = np.sum(area**2, axis=-1) + core * core * np.sum((a - b) ** 2, axis=-1)
    denom = product + dot
    np.divide(transverse, product - dot, where=dot < 0, out=denom)
    return area * (1 / ra + 1 / rb)[:, :, None] / denom[:, :, None]


def matrix(lattice, core, length=None):
    left, right, probes, normal = lattice
    size = len(left)
    result = np.empty((size, size))

    def norm(r):
        return np.sqrt(np.sum(r * r, axis=-1) + core * core)

    for first in range(0, size, 16):
        rows = slice(first, first + 16)
        p = probes[rows, None, :]
        a, b = p - left, p - right
        x, y = norm(a), norm(b)
        contribution = span(a, b, x, y, core)
        if length is None:
            lhs, rhs = leg(a, x, core), leg(b, y, core)
            for j in range(2):
                contribution[:, :, j + 1] += rhs[j] - lhs[j]
        else:
            legs = []
            for v in (left, right):
                end = v.copy()
                end[:, 0] = 1.5 + abs(v[:, 1]) * (tan(35 * pi / 180) - 0.225) + length
                legs.append(p - end)
            c, d = legs
            u, v = norm(c), norm(d)
            contribution += span(b, d, y, v, core) + span(d, c, v, u, core) + span(c, a, u, x, core)
        result[rows] = np.sum(contribution * normal[rows, None, :], axis=-1) / (4 * pi)
    if not np.all(np.isfinite(result)):
        raise ValueError("Invalid influence")
    return result


def loads(left, right, horse):
    # Integrate the cumulative spanwise slope at the 21 cuts before differencing.
    z = 24 * horse * (right[:, 1] - left[:, 1])
    cuts = np.arange(-10, 11) * 0.4
    totals = np.clip((cuts[:, None] - left[:, 1]) / (right[:, 1] - left[:, 1]), 0.0, 1.0) @ z
    return float(z.sum()), float(z @ (0.375 - 0.5 * (left[:, 0] + right[:, 0]))), np.diff(totals)


def run(m, n, d, core, length=None):
    left, right, p, normals = grid(m, n, d)
    a = matrix((left, right, p, normals), core, length)
    b = -20 * normals[:, 2]
    horse = np.linalg.solve(a, b)
    residual = np.linalg.norm(a @ horse - b) / np.linalg.norm(b)
    f, my, bands = loads(left, right, horse)
    return {"F": [0, 0, f], "M": [0, my, 0], "bands": bands, "residual": residual, "horse": horse}


def generate():
    out = {}
    for d in (0, 5):
        for m, n in rings.GRIDS:
            key = rings.case(m, n, d)
            out[key] = {"ideal": rings.observe(run(m, n, d, 0.0))}
            if (m, n) in ((16, 192), (16, 384)):
                out[key]["finite_core"] = rings.observe(run(m, n, d, rings.CORE))
    return out


if __name__ == "__main__":
    print(json.dumps(generate(), indent=2, sort_keys=True, allow_nan=False))
