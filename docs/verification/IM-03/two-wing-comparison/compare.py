"""A16/A39: compare native harmonic outputs to SHARPy at the same physical times."""

import csv
import json
import runpy
import sys
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
base = Path(sys.argv[1]) / "docs/verification/IM-03"
a38 = base / "two-wing-response"
records = a38 / "records"
checked = runpy.run_path(str(a38 / "verify.py"))
assert checked["check"](records) == json.loads((a38 / "verification.json").read_text())
ref = runpy.run_path(str(base / "vmulti-harmonic-v1/reference.py"))
names = ref["MOTIONS"]
omega = ref["OMEGA"]
assert tuple(names) == checked["NAMES"] and omega == checked["OMEGA"]
outputs = checked["OUTPUTS"]
wings, points, normals, forcing, panels = ref["received_context"](0, 2, 8)
r = ref["CORE_RADIUS"]
ages = ref["subdivide"](ref["age_partition"](points, wings), 4)
amp = 0.001


def flatten(dual):
    return dual[:, [2, 4], :].reshape(4, 4).T


def loads(gamma):
    return flatten(
        np.stack(
            [
                ref["loads"](wing, gamma[16 * j : 16 * (j + 1)])
                for j, wing in enumerate(wings)
            ]
        )
    )


def product(row, intervals):
    assert (
        row["case"] == [0, 2, 8]
        and row["age_intervals"] == intervals
        and row["omega"] == omega
    )
    rhs = np.array(row["rhs"])
    np.testing.assert_allclose(
        rhs[..., 0] + 1j * rhs[..., 1], forcing, rtol=0, atol=1e-12
    )
    info = row["drives"]
    assert max(d["all_rows_residual_relative"] for d in info) < 1e-11
    values = np.array([d["observations"] for d in info]).reshape(4, 4, 4)
    assert (values[..., 2:] >= 0).all()
    y = values[..., 0] + 1j * values[..., 1]
    words = np.array(row["gamma"])
    g = words[..., 0] + words[..., 2] + 1j * (words[..., 1] + words[..., 3])
    np.testing.assert_allclose(loads(g), y, rtol=0, atol=1e-8)
    return y


def solve(p):
    # Reevaluate pitch on the new query, keeping the same physical axis.
    rhs = forcing.copy()
    for wing in (0, 1):
        slot = slice(wing * 16, (wing + 1) * 16)
        rhs[slot, 2 * wing + 1] -= 1j * omega * (p[slot, 0] - points[slot, 0])
    a = ref["ring_projection"](p, normals, panels, r)
    data, _ = ref["evaluate"](a, wings, p, normals, rhs, r, ages, 48)
    return flatten(data["dual"])


def measure(n):
    series = []
    bound = []
    time = np.arange(10 * n, 11 * n) * 2 * np.pi / (omega * n)
    phase = np.exp(1j * omega * time)
    for drive in names:
        with np.load(records / f"{drive}-{n}.npz", allow_pickle=False) as f:
            np.testing.assert_allclose(f["time_s"][n:-1], time, rtol=0, atol=1e-13)
            series.append(f["loads"][n:-1])
            # Opposite ring orientation, as checked on a unit square in A15.
            bound.append(-f["gamma"][n:-1].reshape(n, 32))
    series = np.array(series)
    sharp = 2 / (n * amp) * np.einsum("t,dto->do", phase.conj(), series)
    gamma = 2 / (n * amp) * np.einsum("t,dti->id", phase.conj(), np.array(bound))
    with (records / "responses.csv").open() as src:
        rows = [x for x in csv.DictReader(src) if int(x["steps"]) == n]
    for row in rows:
        actual = sharp[names.index(row["drive"]), outputs.index(row["output"])]
        assert abs(actual - complex(float(row["real"]), float(row["imag"]))) < 1e-8
    return series, sharp, loads(gamma), phase


def signal(u, phase):
    return amp * np.real(u[:, None, :] * phase[None, :, None])


def metrics(x, y):
    assert abs(x) > 0 and abs(y) > 0
    return [100 * (abs(x / y) - 1), np.angle(x / y, deg=True)]


source = Path(sys.argv[2]) if len(sys.argv) > 2 else here / "product.jsonl"
coarse, fine = map(json.loads, source.read_text().splitlines())
u = product(coarse, 60)
v = product(fine, 120)
anchor = solve(points)
np.testing.assert_allclose(anchor, u, rtol=0, atol=1e-8)
centers = np.concatenate([ref["quads"](x).mean(axis=1) for x in wings])
shifted = solve(centers)
w = csv.writer(sys.stdout, lineterminator="\n")
w.writerow(
    [
        "steps",
        "drive",
        "output",
        "uv_real",
        "uv_imag",
        "uv_amplitude",
        "uv_phase_deg",
        "sharp_amplitude",
        "sharp_phase_deg",
        "amplitude_delta_percent",
        "phase_delta_deg",
        "max_instant_delta",
        "max_age_delta",
        "location_pct",
        "location_deg",
        "circulation_pct",
        "circulation_deg",
        "load_pct",
        "load_deg",
    ]
)
for n in (64, 128):
    series, sharp, common, phase = measure(n)
    product_time = signal(u, phase)
    if n == 64:
        baseline = product_time
    else:
        np.testing.assert_allclose(product_time[:, ::2], baseline, rtol=0, atol=1e-11)
    np.testing.assert_allclose(
        2 / (n * amp) * np.einsum("t,dto->do", phase.conj(), product_time),
        u,
        rtol=0,
        atol=1e-8,
    )
    diff = np.max(abs(series - product_time), axis=1)
    age = np.max(abs(signal(v - u, phase)), axis=1)
    for d, drive in enumerate(names):
        for j, key in enumerate(outputs):
            y = u[d, j]
            s = sharp[d, j]
            p = shifted[d, j]
            b = anchor[d, j]
            c = common[d, j]
            w.writerow(
                [
                    n,
                    drive,
                    key,
                    y.real,
                    y.imag,
                    abs(y),
                    np.angle(y, deg=True),
                    abs(s),
                    np.angle(s, deg=True),
                    *metrics(s, y),
                    diff[d, j],
                    age[d, j],
                    *metrics(p, b),
                    *metrics(c, p),
                    *metrics(s, c),
                ]
            )
