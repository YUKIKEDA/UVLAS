"""Reconstruct wake paths and recover the real and imaginary parts by direct projection."""

import csv
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

NAMES = ("main-heave", "main-pitch", "tail-heave", "tail-pitch")
OUTPUTS = ("main-Fz", "main-My", "tail-Fz", "tail-My")
OMEGA = 7.179487179487181


def positions(drive, phase, age):
    all_wings = []
    for wing, (root, span, sweep, c, z0, axis) in enumerate(
        ((0.0, 4.0, 35.0, 1.5, 0.0, 0.375), (5.0, 2.5, 20.0, 1.0, 0.6, 5.25))
    ):
        sides = []
        for j in range(-4, 5):
            y = math.copysign(span * math.sin(j * math.pi / 8) ** 2, j)
            x = (
                root
                + abs(y) * math.tan(math.radians(sweep))
                + c * (1 - 0.6 * abs(y) / span)
            )
            z = np.full_like(phase, z0)
            if drive // 2 == wing:
                h = 0.001 * np.cos(phase)
                if drive % 2:
                    z -= (x - axis) * np.sin(h)
                    x = axis + (x - axis) * np.cos(h)
                else:
                    z += h
            sides.append([x + 20.0 * age, np.full_like(phase, y), z])
        all_wings.append(np.stack(sides, axis=-1))
    return np.array(all_wings)


def read(path, i, n):
    m = {64: 469, 128: 937}[n]
    t = 2 * n + 1
    shapes = {
        "loads": (t, 4),
        "time_s": (t,),
        "gamma": (t, 2, 2, 8),
        "shed": (t, 2, 8),
        "front": (t, 2, 3, 9),
        "final_wake": (2, 3, m + 1, 9),
        "final_strength": (2, m, 8),
        "release": (11 * n, 4),
    }
    with np.load(path, allow_pickle=False) as raw:
        assert shapes.keys() == set(raw.files)
        a = {k: raw[k] for k in shapes}
    for key, shape in shapes.items():
        assert a[key].shape == shape and np.isfinite(a[key]).all()
    dt = 2 * np.pi / (n * OMEGA)
    np.testing.assert_allclose(
        a["time_s"], np.arange(9 * n, 11 * n + 1) * dt, atol=1e-13, rtol=0
    )
    age = np.arange(m + 1) * dt
    front = positions(i, OMEGA * a["time_s"], np.zeros(t))
    wake = positions(i, -OMEGA * age, age)
    assert np.max(abs(front - a["front"].transpose(1, 2, 0, 3))) < 1e-13
    error = np.max(abs(wake - a["final_wake"]))
    assert error < 1e-10, error
    assert np.array_equal(
        a["shed"][::-1].transpose(1, 0, 2), a["final_strength"][:, :t]
    )
    assert a["release"][:, 2].max() < 1e-11
    cycle = np.max(abs(a["gamma"][n:] - a["gamma"][: n + 1]))
    digest = hashlib.sha256()
    for key in sorted(shapes):
        digest.update(a[key].astype("<f8").tobytes())
    return a["loads"], {
        "wake_m": float(error),
        "cycle_gamma_m2_s": float(cycle),
        "release_m2_s": float(a["release"][:, 2].max()),
        "values_sha256": digest.hexdigest(),
    }


def check(path):
    with (path / "responses.csv").open() as fp:
        rows = list(csv.DictReader(fp))
    assert len(rows) == 32
    report = {}
    for i, name in enumerate(NAMES):
        for n in (64, 128):
            stem = f"{name}-{n}"
            data, report[stem] = read(path / f"{stem}.npz", i, n)
            if n == 64:
                coarse = data[n:-1]
            for j, col in enumerate(OUTPUTS):
                (row,) = [
                    r
                    for r in rows
                    if r["drive"] == name
                    and r["output"] == col
                    and int(r["steps"]) == n
                ]
                u = data[n:-1, j]
                re = (
                    math.fsum(v * math.cos(math.tau * k / n) for k, v in enumerate(u))
                    * 2000
                    / n
                )
                im = (
                    -math.fsum(v * math.sin(math.tau * k / n) for k, v in enumerate(u))
                    * 2000
                    / n
                )
                values = [re, im, math.hypot(re, im), math.degrees(math.atan2(im, re))]
                target = [
                    float(row[k]) for k in ("real", "imag", "amplitude", "phase_deg")
                ]
                np.testing.assert_allclose(values, target, atol=1e-9, rtol=0)
                assert max(abs(data[n:, j] - data[: n + 1, j])) == float(
                    row["max_cycle_delta"]
                )
                if n == 128:
                    assert max(abs(u[::2] - coarse[:, j])) == float(
                        row["max_halfstep_delta"]
                    )
                else:
                    assert not row["max_halfstep_delta"]
    return report


if __name__ == "__main__":
    print(json.dumps(check(Path(sys.argv[1])), indent=2))
