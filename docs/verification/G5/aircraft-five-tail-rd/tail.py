"""Prepare constrained tail probes and check inertia by Cartesian material lines."""

import json
import sys
from pathlib import Path

import numpy as np
from assemble import spaces
from capture import paths
from numpy.polynomial.legendre import leggauss
from wing_mass import D, cross, dot, point, rule, skin

STRIP, COMMON, _, _ = paths()
X, W = leggauss(8)
Z, DZ = leggauss(3)
Z = np.concatenate([(1 + Z) / 16 + (i - 4) / 8 for i in range(8)])
DZ = np.tile(DZ / 16, 8)
K = float.fromhex("0x1.665a8349d55e1p-4")


def reference(n):
    quad = list(rule(n))
    area = D(0)
    for t, w in quad:
        y = t / 2
        c = D(".16") - D(".096") * y
        for u, v in quad:
            _, a, b, _ = point(c * u, y, 0, True)
            normal = cross(a, b)
            area += w * v * c * dot(normal, normal).sqrt() / 2
    return area, skin(quad, True)[0]


def states():
    j = np.arange(1, 14887).reshape(-1, 3)
    return np.column_stack([np.sin(j), np.cos(j)])


def inside(row):
    start = 468 + 642 * row
    return slice(start, start + 642)


def prepare(dest):
    x = states()
    with (dest / "probe.txt").open("w") as f:
        for i in range(7):
            full = []
            for o in range(2):
                a, b = spaces(COMMON, "tail", i, o)
                full.append(a @ x[inside(i)] + b @ x[:468])
            values = np.column_stack(full)
            start = 0
            for p in range(5):
                j = 5 * i + p
                with np.load(STRIP / f"tail-{j}.npz") as data:
                    q, keys = data["q"], data["keys"]
                assert np.all(np.diff(keys) > 0)
                coeff = q @ values[start : start + q.shape[1]]
                start += q.shape[1]
                print(81 + j, len(q), file=f)
                np.savetxt(f, np.column_stack([keys, coeff]), fmt=["%d"] + ["%.17g"] * 12)
            assert start == len(values) == 1595


def direct(row, p, keys, coeff):
    left = 0.16 - 0.096 * row / 14
    result = np.zeros((2, 2, 2))
    basic = np.zeros_like(result)
    kg = np.zeros(8)
    for cell in range(16):
        i, j = divmod(cell, 4)
        t = np.repeat((X + 1 + 2 * j) / 8, 8)
        c = 0.16 - 0.096 * (row + t) / 14
        lo = (p * c + left * i / 4) / 5
        hi = np.minimum((p + 1) * c, p * c + left * (i + 1) / 4) / 5
        a = lo + (hi - lo) * np.tile((1 + X) / 2, 8)
        da = (hi - lo) * np.outer(W, W).ravel() / (14 * 16)
        one = np.ones_like(t)
        chord = np.column_stack([one, one * 0, (c - 2 * a) * 0.1])
        span = np.column_stack([one * K, one, -0.0096 * a])
        normal = np.cross(chord, span)
        nz = 1 / np.linalg.norm(normal, axis=1)
        normal *= nz[:, None]

        def tangent(line, x, y, *, span=span, chord=chord, normal=normal, nz=nz):
            b = np.cross([0, 0, x], span) + np.cross(chord, [0, 0, y])
            dn = (b - normal * np.sum(b * normal, axis=1)[:, None]) * nz[:, None]
            return line[:, None, :] + 0.0006 * Z[None, :, None] * dn[:, None, :]

        r = tangent(chord, -0.2, -0.0096)
        s = tangent(span, -0.0096, 0)
        volume = np.sum(np.cross(r, s) * normal[:, None, :], axis=2)
        assert np.min(volume) > 0
        dm = 0.96 * volume * da[:, None] * DZ
        kg += dm.reshape(-1, 8, 3).sum(axis=(0, 2))
        u = 8 * (5 * a - p * c) / left - 2 * i - 1
        v = 8 * t - 2 * j - 1
        values = np.empty((3, len(t), 12))
        for k in range(3):
            take = keys // 1024 == 3 * cell + k
            m, n = keys[take] // 32 % 32, keys[take] % 32
            table = np.zeros((m.max() + 1, n.max() + 1, 12))
            table[m, n] = coeff[take]
            values[k] = np.polynomial.polynomial.polyval2d(u, v, table).T * 0.001
        values[1] *= (nz * nz * nz)[:, None]
        speed = np.einsum("kni,kj->nji", values, np.array([Z * 0 + 1, Z, Z * Z])).reshape(
            64, 24, 2, 2, 3
        )
        result += np.einsum("nj,njoac,njobc->oab", dm, speed, speed)
        center = values[0].reshape(64, 2, 2, 3)
        basic += np.einsum("n,noac,nobc->oab", dm.sum(axis=1), center, center)
    return result, basic, kg


def compare(dest):
    a, b = reference(16), reference(20)
    assert all(abs(x - y) <= D("1e-12") * y for x, y in zip(a, b, strict=True))
    area, mass, count, *layers = np.loadtxt(dest / "measure.txt")
    assert count == 860160
    f = np.zeros((2, 4962, 6))
    expected = np.zeros((2, 2, 2))
    simple = np.zeros_like(expected)
    kg = np.zeros(8)
    with (dest / "probe.txt").open() as probes, (dest / "force.txt").open() as forces:
        for i in range(7):
            blocks = []
            for p in range(5):
                j = 5 * i + p
                with np.load(STRIP / f"tail-{j}.npz") as data:
                    q, keys = data["q"], data["keys"]
                assert list(map(int, probes.readline().split())) == [81 + j, len(q)]
                x, y = [np.loadtxt(file, max_rows=len(q)) for file in (probes, forces)]
                for values in (x, y):
                    assert np.array_equal(values[:, 0], keys) and np.isfinite(values).all()
                blocks.append(q.T @ y[:, 1:])
                e, s, layers_kg = direct(i, p, keys, x[:, 1:])
                expected += e
                simple += s
                kg += layers_kg
            for o, r in enumerate(np.split(np.vstack(blocks), 2, axis=1)):
                core, bound = spaces(COMMON, "tail", i, o)
                f[o, inside(i)] = core.T @ r
                f[o, :468] += bound.T @ r
        assert not probes.read().strip() and not forces.read().strip()
    test = states().reshape(-1, 2, 3)

    def project(start):
        return np.einsum("nac,onbc->oab", test[start:], f[:, start:].reshape(2, -1, 2, 3))

    work = project(0)
    limit = 1e-9 + 1e-5 * abs(expected)
    ratio = np.max(abs(work - expected) / limit)
    bad = np.array([np.max(abs(y - expected) / limit, axis=(1, 2)) for y in (project(468), simple)])
    relative = abs(np.array([area, mass]) / np.array(b, dtype=float) - 1)
    each = np.max(abs(layers / kg - 1))
    ok = (
        max(relative.max(), each) <= 1e-8
        and np.all(np.diagonal(work, axis1=1, axis2=2) > 0)
        and ratio <= 1
        and np.min(bad) > 1
    )
    np.savez(dest / "tail.npz", u=test[:, 1].ravel(), v=f[0, :, 3:].ravel())
    return {
        "reference16": list(map(str, a)),
        "reference20": list(map(str, b)),
        "points": int(count),
        "area": area,
        "kg": mass,
        "relative": relative,
        "layers": layers,
        "layer_relative": each,
        "work": work,
        "direct": expected,
        "ratio": ratio,
        "omit_shared": bad[0],
        "omit_gradient": bad[1],
        "passed": bool(ok),
    }


if __name__ == "__main__":
    folder = Path(sys.argv[2])
    if sys.argv[1] == "prepare":
        prepare(folder)
    else:
        result = compare(folder)
        print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
        raise SystemExit(not result["passed"])
