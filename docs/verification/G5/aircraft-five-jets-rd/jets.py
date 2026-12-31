"""Check all local kinematic columns for a layered skin chart."""

import json
import os
from collections import Counter
from pathlib import Path
from time import perf_counter
from unittest.mock import patch

import cells
import coupled
import elastic
import numpy as np
from direct_mass import rebuild
from mechanics import LAW
from numpy.polynomial.legendre import leggauss

INDEX = (0, 1, 2, 1, 0, 0), (0, 1, 2, 2, 2, 1)
AXES = np.array([0, 0, 0, 1, 1, 1, 2, 2])
EYE = np.eye(3)
TIMES = Counter()
ANGLES = np.deg2rad(
    [layer["axis"]["angle"]["value"][0] for layer in elastic.MODEL["shells"][6]["layers"]]
)
MATERIAL = elastic.MODEL["materials"][0]


def depth(count):
    z, w = leggauss(count)
    d = ((np.arange(8)[:, None] + (1 + z) / 2) / 8).ravel()
    return d, np.tile(w, 8) * 0.001 / 16, np.repeat(ANGLES, count)


def compressed(g):
    start = perf_counter()
    d, w, ang = depth(7)
    rot = np.broadcast_to(EYE, (len(d), 3, 3)).copy()
    rot[:, 0, 0] = rot[:, 1, 1] = np.cos(ang)
    rot[:, 1, 0] = np.sin(ang)
    rot[:, 0, 1] = -np.sin(ang)
    frame = g["axes"][:, None] @ rot
    jac = g["base"][:, None] + 0.001 * d[:, None, None] * g["rate"][:, None]
    inv = np.linalg.inv(jac)
    pull = inv @ frame
    weight = g["area"][:, None] * w * np.linalg.det(jac)
    assert np.all(weight > 0)
    poly = np.column_stack([1 + 0 * d, d, d * d, 1 + 0 * d, d, d * d, 1000 + 0 * d, 2000 * d])
    grad = pull[:, :, AXES] * poly[None, :, :, None]
    tensor = grad[:, :, :, :, None, None] * frame[:, :, None, None, :, :]
    # Reorder to (point, depth, generalized column, output strain indices).
    cols = np.empty((*weight.shape, 6, 24))
    for k, (i, j) in enumerate(zip(*INDEX, strict=True)):
        val = tensor[:, :, :, i, :, j]
        if i != j:
            val = val + tensor[:, :, :, j, :, i]
        cols[:, :, k] = val.reshape(*weight.shape, 24)
    root = np.linalg.cholesky(LAW).T
    weighted = (root @ cols) * np.sqrt(weight)[:, :, None, None]
    stream = weighted.reshape(len(weight), 336, 24)
    TIMES["matrix"] += perf_counter() - start
    start = perf_counter()
    r = np.linalg.qr(stream, mode="r")
    assert r.shape == (len(weight), 24, 24)
    out = r.swapaxes(1, 2) @ r
    TIMES["qr"] += perf_counter() - start
    return out


def direct(g):
    start = perf_counter()
    d, w, ang = depth(9)
    base = g["base"]
    normal = base[:, :, 2]
    tu = base[:, None, :, 0] + (0.001 * d[:, None]) * g["rate"][:, None, :, 0]
    tw = base[:, None, :, 1] + (0.001 * d[:, None]) * g["rate"][:, None, :, 1]
    n = normal[:, None, :]
    area = np.cross(tu, tw)
    det = np.sum(area * n, axis=-1)
    assert np.all(det > 0)
    grad = np.stack([np.cross(tw, n), np.cross(n, tu), area], axis=-2) / det[..., None, None]
    axis0 = EYE[1] - normal * normal[:, 1:2]
    axis0 /= np.linalg.norm(axis0, axis=1)[:, None]
    axis1 = np.cross(normal, axis0)
    c, s = np.cos(ang)[:, None], np.sin(ang)[:, None]
    m0 = axis0[:, None] * c + axis1[:, None] * s
    m1 = axis1[:, None] * c - axis0[:, None] * s
    m2 = np.broadcast_to(n, m0.shape)
    frame = np.stack((m0, m1, m2), axis=-1)
    one = np.ones_like(d)
    powers = np.stack((one, d, d**2, one, d, d**2, one / 0.001, 2 * d / 0.001), axis=1)
    spatial = grad[:, :, AXES] * powers[None, :, :, None]
    spatial = spatial.reshape(-1, 8, 3)
    frame = frame.reshape(-1, 3, 3)
    # Full physical gradient for each of three displacement axes.
    strain = np.empty((len(frame), 8, 3, 6))
    for j in range(3):
        f = EYE[j][:, None] * spatial[:, :, None, :]
        eps = (f + f.swapaxes(-1, -2)) / 2
        local = frame[:, None].swapaxes(-1, -2) @ eps @ frame[:, None]
        strain[:, :, j] = local[:, :, INDEX[0], INDEX[1]] * np.array([1, 1, 1, 2, 2, 2])
    e = MATERIAL["young"]
    compliance = np.diag(1 / np.array([*e, *MATERIAL["shear"]]))
    for (i, j), nu in zip([(0, 1), (0, 2), (1, 2)], MATERIAL["poisson"], strict=True):
        compliance[i, j] = compliance[j, i] = -nu / e[i]
    strain = strain.reshape(-1, 24, 6)
    stress = strain @ np.linalg.inv(compliance)
    wt = g["area"][:, None] * w * det
    stress *= wt.reshape(-1, 1, 1)
    b = strain.transpose(0, 2, 1).reshape(len(base), -1, 24)
    out = stress.transpose(0, 2, 1).reshape(len(base), -1, 24).swapaxes(-1, -2) @ b
    TIMES["direct"] += perf_counter() - start
    return out


def chunks(g):
    base = np.stack((g.pt, g.pw, g.n), axis=-1).astype(float)
    rate = np.stack((g.nt, g.nw, g.n * 0), axis=-1).astype(float)
    span = EYE[1] - base[:, :, 2] * base[:, 1, 2, None]
    span /= np.linalg.norm(span, axis=1)[:, None]
    axes = np.stack((span, np.cross(base[:, :, 2], span), base[:, :, 2]), axis=-1)
    for start in range(0, len(g.t), 192):
        sl = slice(start, start + 192)
        yield {"base": base[sl], "rate": rate[sl], "axes": axes[sl], "area": g.area[sl]}


def errors(a, b):
    diff = a - b
    cols = np.linalg.norm(diff, axis=-2) / np.linalg.norm(b, axis=-2)
    return np.max(cols), np.max(
        np.linalg.norm(diff, axis=(-2, -1)) / np.linalg.norm(b, axis=(-2, -1))
    )


def measure(row, p, n):
    start = perf_counter()
    before = TIMES.copy()
    cells.N = n
    cells.X, cells.W = leggauss(n)
    stations = coupled.stations(row)
    count = 0
    total = np.zeros((24, 24))
    worst = np.zeros(2)
    for _, j, g in cells.regions(row, p, stations):
        rebuild(row, g, j)
        count += len(g.t)
        for chunk in chunks(g):
            obs = direct(chunk)
            if n == 16:
                primary = compressed(chunk)
                worst = np.maximum(worst, errors(primary, obs))
                total += primary.sum(axis=0)
            else:
                total += obs.sum(axis=0)
    elapsed = perf_counter() - start
    profile = TIMES - before
    profile["geometry_and_checks"] = elapsed - sum(profile.values())
    return total, count, worst, dict(profile)


def run(row, p):
    with patch.object(cells, "projected", coupled.projected):
        primary, n, local, main = measure(row, p, 16)
        other, m, _, reference = measure(row, p, 18)
    reported = errors(primary, other)
    mutation = primary.copy()
    mutation[-1, :] = mutation[:, -1] = 0
    omitted = errors(mutation, other)[0]
    passed = max(*reported, *local) <= 1e-12 and omitted > 1e-12
    return {
        "strip": row,
        "panel": p,
        "points": [n, m],
        "local": local.tolist(),
        "whole": reported,
        "omitted": omitted,
        "passed": bool(passed),
    }, {"primary": main, "reference": reference}


if __name__ == "__main__":
    output, profile = run(1, 1)
    (Path(os.environ["JETS"]) / "profile.json").write_text(
        json.dumps(profile, indent=2, allow_nan=False)
    )
    print(json.dumps(output, indent=2, allow_nan=False))
