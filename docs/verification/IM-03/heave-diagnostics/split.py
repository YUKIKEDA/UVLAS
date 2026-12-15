"""Replay A13; vary only the derivative passed to the SHARPy force routine."""

import contextlib
import csv
import hashlib
import io
import json
import runpy
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace

import numpy as np
from sharpy.aero.utils import uvlmlib

root = Path(sys.argv[1]).resolve()
ref = root / "docs/verification/IM-03/sharpy-heave"
script = (ref / "run.py").read_bytes()
assert (
    hashlib.sha256(script).hexdigest()
    == "3a165f2ed86a660fa7bbdcbe369d147c9f540708388367b881580824c306eecd"
)
force = uvlmlib.uvlm_calculate_unsteady_forces


def integrate(f, z):
    m = np.cross(z.T - [0.375, 0.0, 0.0], f[:3].T) + f[3:].T
    return np.array([f[2].sum(), m[:, :, 1].sum()])


def coefficients(points, vertices, radius, omega, boundaries):
    closed = vertices.copy()
    closed[-1, :, 0] += 128.0
    matrix = np.array(
        [
            sum(
                refcode["segment"](points, p[i], p[(i + 1) % 4], radius)[0]
                for i in range(4)
            )
            for p in refcode["quads"](closed)
        ]
    ).T.astype(complex)
    matrix[:, -4:] += refcode["wake_update"](
        points, vertices[-1], radius, omega, boundaries, order=16
    )
    return np.linalg.solve(matrix, np.full(8, 1j * omega))


def check_point(a, dot):
    z = a.zeta[0]
    vertices = z.transpose(1, 2, 0)
    centers = refcode["quads"](vertices).mean(axis=1)
    uvpoints = points.copy()
    uvpoints[:, 2] = z[2, 0, 0]

    def induced(p):
        total = -dot
        for grid, values in [(z, a.gamma[0]), (a.zeta_star[0], a.gamma_star[0])]:
            total += uvlmlib.get_induced_velocity_cpp(
                SimpleNamespace(M=values.shape[0], N=values.shape[1]),
                np.ascontiguousarray(grid),
                np.ascontiguousarray(values),
                np.ascontiguousarray(p),
                radius,
            )[2]
        return total

    rc = np.abs([induced(p) for p in centers])
    ru = np.abs([induced(p) for p in uvpoints])
    assert rc.max() < 1e-12 and ru[:4].max() < 1e-12 and ru[4:].min() > 1e-5
    print("residuals", rc.max(), ru[4:].min(), ru[4:].max(), file=sys.stderr)


def simulate(n, length):
    g = []
    samples = []

    def measure(a, s, opt):
        dt = opt["dt"]
        gamma = a.gamma[0]
        force(a, s, opt)
        z = a.zeta[0]
        if len(g) == 10 * n + n // 4:
            check_point(a, a.zeta_dot[0][2, 0, 0])
        b = a.forces[0]
        d = a.dynamic_forces[0]
        rate = a.gamma_dot[0]
        if len(g) >= 2:
            original = d.copy()
            prev = rate.copy()
            state = [z, gamma, b, a.zeta_star[0], a.gamma_star[0]]
            backup = [x.copy() for x in state]
            assert np.array_equal(prev, (gamma - g[-1]) / dt)
            rate[:] = (3 * gamma - 4 * g[-1] + g[-2]) / (2 * dt)
            force(a, s, opt)
            assert all(
                np.array_equal(a1, a2) for a1, a2 in zip(state, backup, strict=True)
            )
            samples.append([integrate(b, z), integrate(original, z), integrate(d, z)])
            rate[:] = prev
            d[:] = original
        g.append(gamma.copy())

    uvlmlib.uvlm_calculate_unsteady_forces = measure
    original = sys.argv
    try:
        with TemporaryDirectory() as tmp:
            out = Path(tmp) / "history.csv"
            sys.argv = [
                str(ref / "run.py"),
                str(root / "tests/aero/fixtures/finite-wing-drag-refinement-v1.json"),
                str(out),
                str(n),
            ]
            run = script.decode().replace("np.ceil(128 /", f"np.ceil({length} /")
            trial = Path(tmp) / "run.py"
            trial.write_text(run)
            with contextlib.redirect_stdout(io.StringIO()):
                env = runpy.run_path(str(trial))
            assert env["rows"] == int(np.ceil(length / (20 * env["dt"])))
            if length == 128:
                name = "history.csv" if n == 64 else f"history-{n}.csv"
                assert out.read_bytes() == (ref / name).read_bytes()
            with out.open() as fp:
                raw = list(csv.DictReader(fp))
    finally:
        sys.argv = original
        uvlmlib.uvlm_calculate_unsteady_forces = force
    assert len(samples) == 11 * n - 1
    loads = np.array(samples)[-n - 1 : -1]
    for step, row in enumerate(raw[n:-1]):
        np.testing.assert_allclose(
            loads[step, :2].sum(axis=0),
            [float(row["Fz_N"]), float(row["My_Nm"])],
            atol=1e-13,
            rtol=0,
        )
    # BDF2 applied to the same samples is 1.5*D1(t)-0.5*D1(t-dt).
    prior = np.array(samples)[-n - 2 : -2, 1]
    np.testing.assert_allclose(
        loads[:, 2], 1.5 * loads[:, 1] - 0.5 * prior, rtol=0, atol=1e-12
    )
    return (
        env,
        np.fft.fft(g[-n - 1 : -1], axis=0)[1].ravel() * 2 / n / 0.001,
        np.fft.fft(loads, axis=0)[1] * 2 / n / 0.001,
    )


u = np.array(
    [
        complex(*map(float, x.split()[2:4]))
        for x in (ref / "product.txt").read_text().splitlines()
    ]
)
w = csv.writer(sys.stdout, lineterminator="\n")
w.writerow(
    [
        "steps",
        "length_m",
        "output",
        "term",
        "real",
        "imag",
        "amp_delta_pct",
        "phase_delta_deg",
    ]
)
refcode = runpy.run_path(str(ref.parent / "finite-wing-unsteady-v1/small_reference.py"))
reference_load = refcode["observations"]
source = json.loads(
    (root / "tests/aero/fixtures/finite-wing-drag-refinement-v1.json").read_bytes()
)
points = np.array(source["cases"][0]["collocations_m"])
radius = source["core_m"]


def check_orientation():
    # Unit circulation above a square fixes each ring's sign before any force comparison.
    grid = np.array(
        [[[0.0, 0.0], [1.0, 1.0]], [[0.0, 1.0], [0.0, 1.0]], [[0.0, 0.0], [0.0, 0.0]]]
    )
    point = np.array([0.5, 0.5, 0.2])
    vz = uvlmlib.get_induced_velocity_cpp(
        SimpleNamespace(M=1, N=1), grid, np.ones((1, 1)), point, radius
    )[2]
    panel = refcode["quads"](grid.transpose(1, 2, 0))[0]
    test = sum(
        refcode["segment"](point[None, :], panel[i], panel[(i + 1) % 4], radius)[0][0]
        for i in range(4)
    )
    assert vz > 0 and test < 0


check_orientation()
known = next(
    x
    for x in json.loads(
        (root / "tests/aero/fixtures/finite-wing-harmonic-m2n4-v1.json").read_bytes()
    )["cases"]
    if x["k"] == 0.2 and x["motion"] == "heave"
)
gu = np.array([complex(*v) for v in known["gamma"]])
for count, length in [(64, 128), (32, 128), (128, 128), (64, 64), (64, 32)]:
    env, gs, (steady, first, second) = simulate(count, length)
    vertices = env["grid"].transpose(1, 2, 0)
    omega = env["omega"]
    np.testing.assert_allclose(
        reference_load(vertices, gu, omega), u, atol=1e-9, rtol=0
    )
    gs = -gs
    bounds = np.r_[known["panel_starts"], 128 / 20]
    np.testing.assert_allclose(
        coefficients(points, vertices, radius, omega, bounds), gu, atol=1e-11, rtol=0
    )
    gc = coefficients(
        refcode["quads"](vertices).mean(axis=1), vertices, radius, omega, bounds
    )
    moved = reference_load(vertices, gc, omega)
    common = reference_load(vertices, gs, omega)
    edge = reference_load(vertices, gs, 0.0)
    # The ordered SHARPy ring has the reverse circulation convention.
    assert (
        np.max(np.abs(edge - steady)) < 1e-3 and np.min(np.abs(edge + steady)) > 1000.0
    )
    # Project the dynamic-force response onto the same frequency symbol.
    symbol = (1 - np.exp(-2j * np.pi / count)) / env["dt"]
    corrected = steady + first * 1j * omega / symbol
    print("max edge delta", np.max(np.abs(edge - steady)), file=sys.stderr)
    if length != 128 or count != 64:
        moved = None

    for i, key in enumerate(("Fz", "My")):
        for name, val in [
            ("moved", moved),
            ("corrected", corrected),
            ("common", common),
            ("edge", edge),
            ("forces", steady),
            ("dynamic1", first),
            ("dynamic2", second),
            ("total1", steady + first),
            ("total2", steady + second),
        ]:
            if val is None:
                continue
            x = val[i]
            delta = (
                [100 * (abs(x / u[i]) - 1), np.angle(x / u[i], deg=True)]
                if name.startswith(("common", "total", "moved", "corrected"))
                else ["", ""]
            )
            w.writerow([count, length, key, name, x.real, x.imag, *delta])
    sys.stdout.flush()
