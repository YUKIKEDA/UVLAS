"""Independent Cartesian material-line integration and assembled transpose."""

import json
import sys
from pathlib import Path

import numpy as np
from assemble import spaces
from numpy.polynomial.legendre import leggauss
from prepare import states

K = float.fromhex("0x1.74b49cf3902d4p-2")
X, W = leggauss(8)
Z, D = leggauss(3)
Z = np.concatenate([(Z + 1) / 16 + (i - 4) / 8 for i in range(8)])
D = np.tile(D / 16, 8)


def direct(row, col, keys, coeff):
    left = 0.4 - row * 0.075 / 6
    result = np.zeros((2, 2, 2))
    no_gradient = np.zeros_like(result)
    layers = np.zeros(8)
    for cell in range(16):
        i, j = divmod(cell, 4)
        t = np.repeat((X + 2 * j + 1) / 8, 8)
        y = (row + t) * 0.075
        c = 0.4 - y / 6
        lo = (col * c + i * left / 4) / 5
        hi = np.minimum((col + 1) * c / 5, (col * c + (i + 1) * left / 4) / 5)
        a = lo + (hi - lo) * np.tile((1 + X) / 2, 8)
        da = (hi - lo) * np.outer(W, W).ravel() * 0.075 / 16
        ones = np.ones_like(t)
        chord = np.column_stack((ones, ones * 0, (c - 2 * a) / 5))
        span = np.column_stack((ones * K, ones, 0.04 - a / 30))
        normal = np.cross(chord, span)
        nz = 1 / np.linalg.norm(normal, axis=1)
        normal *= nz[:, None]

        def offset(tangent, p, q, *, span=span, chord=chord, normal=normal, nz=nz):
            raw = np.cross([0, 0, p], span) + np.cross(chord, [0, 0, q])
            change = (raw - normal * np.sum(raw * normal, axis=1)[:, None]) * nz[:, None]
            return tangent[:, None, :] + 0.001 * Z[None, :, None] * change[:, None, :]

        r = offset(chord, -0.4, -1 / 30)
        s = offset(span, -1 / 30, 0)
        vol = np.sum(normal[:, None, :] * np.cross(r, s), axis=2)
        assert np.all(vol > 0)
        dm = vol * da[:, None] * D * 1.6
        layers += dm.reshape(-1, 8, 3).sum(axis=(0, 2))
        u = 8 * (5 * a - col * c) / left - 2 * i - 1
        v = 8 * (y / 0.075 - row) - 2 * j - 1
        values = np.empty((3, len(u), 12))
        for mode in range(3):
            select = keys // 1024 == 3 * cell + mode
            m = keys[select] // 32 % 32
            n = keys[select] % 32
            table = np.zeros((m.max() + 1, n.max() + 1, 12))
            table[m, n] = coeff[select]
            values[mode] = np.polynomial.polynomial.polyval2d(u, v, table).T * 0.001
        values[1] *= nz[:, None] ** 3
        velocity = np.einsum("knc,kj->njc", values, np.array([Z**k for k in range(3)])).reshape(
            64, 24, 2, 2, 3
        )
        result += np.einsum("nj,njoac,njobc->oab", dm, velocity, velocity)
        basic = values[0].reshape(64, 2, 2, 3)
        no_gradient += np.einsum("n,noac,nobc->oab", np.sum(dm, axis=1), basic, basic)
    return result, no_gradient, layers


def run(strip, common, whole, retain, dest):
    ref = json.loads((dest / "reference.json").read_text())
    area, mass, count, *layers = np.loadtxt(dest / "measure.txt")
    assert count == 1966080
    f = np.zeros((2, 8009, 6))
    first = np.zeros_like(f)
    expected = np.zeros((2, 2, 2))
    negative = np.zeros_like(expected)
    kg = np.zeros(8)
    with (dest / "probe.txt").open() as probe, (dest / "force.txt").open() as force:
        for i in range(16):
            blocks = []
            for p in range(5):
                idx = 5 * i + p
                with np.load(strip / f"coupled-{idx}.npz") as data:
                    q, keys = data["q"], data["keys"]
                assert list(map(int, probe.readline().split())) == [idx + 1, len(q)]
                given = np.loadtxt(probe, max_rows=len(q))
                y = np.loadtxt(force, max_rows=len(q))
                for a in (given, y):
                    assert np.array_equal(a[:, 0], keys) and np.isfinite(a).all()
                blocks.append(q.T @ y[:, 1:])
                m, g, w = direct(i, p, keys, given[:, 1:])
                expected += m
                negative += g
                kg += w
            for o, r in enumerate(np.split(np.vstack(blocks), 2, axis=1)):
                if i == 0:
                    first[o, :1169] = np.load(retain / f"first{o}.npy")[:1595].T @ r
                else:
                    core, bound = spaces(common, "coupled", i, o)
                    with np.load(whole / "early" / f"projection{o}.npz") as source:
                        f[o, :1169] += source["keep"][456:1210].T @ (bound.T @ r)
                    start = 1169 + (i - 1) * 456
                    f[o, start : start + 456] = core.T @ r
        assert not probe.read().strip() and not force.read().strip()

    def project(array):
        return np.einsum("nac,onbc->oab", states().reshape(-1, 2, 3), array.reshape(2, -1, 2, 3))

    work = project(f + first)
    limit = 1e-9 + 1e-5 * abs(expected)
    ratio = np.max(abs(work - expected) / limit)
    bad = [
        np.max(abs(other - expected) / limit, axis=(1, 2)).tolist()
        for other in (project(f), negative)
    ]
    error = np.abs(np.array([area, mass]) / np.array(ref["20"], dtype=float) - 1)
    each = np.max(abs(layers / kg - 1))
    assert np.all(np.isfinite(work)) and np.all(np.diagonal(work, axis1=1, axis2=2) > 0)
    return {
        "area": area,
        "kg": mass,
        "relative": error.tolist(),
        "layers": layers,
        "layer_relative": each,
        "work": work.tolist(),
        "direct": expected.tolist(),
        "ratio": ratio,
        "omit_first": bad[0],
        "omit_gradient": bad[1],
        "pass": bool(error.max() <= 1e-8 and each <= 1e-8 and ratio <= 1 and np.min(bad) > 1),
    }


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
