"""A37: independent swept-wing geometry and signed drive checks."""

import hashlib
import json
import math
import sys
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from sharpy.aero.utils import uvlmlib
from sharpy.utils.datastructures import AeroTimeStepInfo

SHA = "5f9b8603a48de1548c8a2e56145cbf5f51ca80772f9f2dd1d1808f080a040790"
PIVOTS = np.array([[0.375, 0.0, 0.0], [5.25, 0.0, 0.6]])
OMEGA = 2 * 0.2 * 20.0 / 1.114285714285714
AMPLITUDE = 0.001
DRIVES = ["main-heave", "main-pitch", "tail-heave", "tail-pitch"]


def geometry():
    vertices = []
    points = []
    # Half-span stations from tip to root, then root to tip.
    for x0, b, c, sweep, z in [(0.0, 4.0, 1.5, 35, 0.0), (5.0, 2.5, 1.0, 20, 0.6)]:
        y = (
            b
            * np.sign(np.arange(-4, 5))
            * (1 - np.cos(np.abs(np.arange(-4, 5)) * np.pi / 4))
            / 2
        )
        chord = c * (1 - 0.6 * np.abs(y) / b)
        le = x0 + np.abs(y) * math.tan(math.radians(sweep))

        def section(f, le=le, chord=chord, y=y, z=z):
            return np.stack([le + f * chord, y, np.full(9, z)], axis=1)

        vertices.append([section(f) for f in [0.125, 0.625, 1.0]])
        points.append([(section(f)[1:] + section(f)[:-1]) / 2 for f in [0.375, 0.875]])
    return np.array(vertices), np.array(points)


def centers(z):
    return (z[:, :-1, :-1] + z[:, 1:, :-1] + z[:, :-1, 1:] + z[:, 1:, 1:]) / 4


def motion(grid, drive, phase, amplitude=AMPLITUDE, axes=PIVOTS):
    wing = drive // 2
    q = amplitude * math.cos(phase)
    dq = -OMEGA * amplitude * math.sin(phase)
    z = grid.copy()
    vel = np.zeros_like(z)
    if drive % 2:
        c, s = math.cos(q), math.sin(q)
        delta = (grid[wing] - axes[wing]) @ np.array(
            [[c, 0, -s], [0, 1.0, 0], [s, 0, c]]
        )
        z[wing] = axes[wing] + delta
        vel[wing] = np.cross([0, dq, 0], delta)
    else:
        z[wing, ..., 2] += q
        vel[wing, ..., 2] = dq
    return z, vel


def make_state(grid, drive, n):
    dt = 2 * np.pi / (n * OMEGA)
    rows = math.ceil(128 / (20 * dt))
    a = AeroTimeStepInfo(
        np.array([[2, 8]] * 2, dtype=np.uint32),
        np.array([[rows, 8]] * 2, dtype=np.uint32),
    )
    start, _ = motion(grid, drive, 0.0)
    for w in range(2):
        a.u_ext[w][0] = 20.0
        a.u_ext_star[w][0] = 20.0
        a.zeta_star[w][:] = start[w, -1].T[:, None, :]
        a.zeta_star[w][0] += 20 * dt * np.arange(rows + 1)[:, None]
    s = SimpleNamespace(for_vel=np.zeros(6), cga=lambda: np.eye(3))
    opts = {
        "num_cores": 1,
        "convection_scheme": 2,
        "dt": dt,
        "iterative_solver": False,
        "iterative_tol": 1e-4,
        "iterative_precond": False,
        "cfl1": True,
        "vortex_radius": 1e-5,
        "vortex_radius_wake_ind": 1e-5,
        "interp_coords": 0,
        "filter_method": 0,
        "interp_method": 0,
        "yaw_slerp": 0.0,
        "quasi_steady": False,
        "only_nonlifting": False,
        "phantom_wing_test": False,
        "ignore_first_x_nodes_in_force_calculation": 0,
        "rho": 1.2,
        "centre_rot": np.zeros(3),
    }
    return a, s, opts


def advance(grid, drive, n, i, a, s, opt):
    z, vel = motion(grid, drive, 2 * np.pi * (i % n) / n)
    for w in range(2):
        a.zeta[w][:] = z[w].transpose(2, 0, 1)
        a.zeta_dot[w][:] = vel[w].transpose(2, 0, 1)
        a.forces[w].fill(0.0)
    uvlmlib.uvlm_solver(i, a, s, opt)
    return z, vel


def release(a, z, vel, old_bound, old_wake, dt):
    front = np.array([w[:, :2].transpose(1, 2, 0) for w in a.zeta_star])
    np.testing.assert_allclose(front[:, 0], z[:, -1], atol=1e-13, rtol=0)
    ctr = centers(np.concatenate((z[:, -2:-1], front), axis=1))
    spacing = np.linalg.norm(ctr[:, 0] - ctr[:, 1], axis=2)
    speed = np.linalg.norm([20.0, 0.0, 0.0] - centers(vel)[:, -1], axis=2)
    k = speed * dt / spacing
    current = np.array([w[0] for w in a.gamma_star])
    err = np.max(abs(current - (old_wake + k * (old_bound - old_wake))))
    assert err < 1e-11, err
    return (
        float(k.min()),
        float(k.max()),
        float(err),
        float(np.max(abs(current - old_bound))),
    )


def normals(grid):
    d = grid[:, 1:, :-1] - grid[:, :-1, :-1]
    e = grid[:, :-1, 1:] - grid[:, :-1, :-1]
    v = np.cross(d, e)
    return v / np.linalg.norm(v, axis=-1)[..., None]


def normal_rhs(grid, points, drive, phase, eps, axes):
    z, _ = motion(grid, drive, phase, eps, axes)
    _, v = motion(points, drive, phase, eps, axes)
    return np.sum((v - [20.0, 0.0, 0.0]) * normals(z), axis=-1)


def tangent(grid, points, drive, axes=PIVOTS):
    def sample(phase):
        def central(eps):
            up = normal_rhs(grid, points, drive, phase, eps, axes)
            lo = normal_rhs(grid, points, drive, phase, -eps, axes)
            return (up - lo) / (2 * eps)

        return (4 * central(0.0005) - central(0.001)) / 3

    return (sample(0) - 1j * sample(math.pi / 2)).ravel()


def check_native(grid, points, drive, n):
    a, s, opts = make_state(grid, drive, n)
    z, _ = advance(grid, drive, n, 0, a, s, opts)
    previous = z[:, -1].copy()
    # Distinct old values expose any mixing between strips or between wings.
    b = (np.arange(16).reshape(2, 8) + 1) / 16
    w = -b - 0.5
    for j in range(2):
        a.gamma[j][-1] = b[j]
        a.gamma_star[j][0] = w[j]
    z, vel = advance(grid, drive, n, 1, a, s, opts)
    kmin, kmax, error, copy_error = release(a, z, vel, b, w, opts["dt"])
    second = np.array([x[:, 1].T for x in a.zeta_star])
    np.testing.assert_allclose(
        second, previous + [20 * opts["dt"], 0.0, 0.0], atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        np.array([x[1] for x in a.gamma_star]), w, atol=1e-13, rtol=0
    )
    assert copy_error > 0.01
    # Discard the marker state. Start again with zero initial wake strength.
    a, s, opts = make_state(grid, drive, n)
    for step in range(2):
        z, vel = advance(grid, drive, n, step, a, s, opts)
    unit = np.array(a.normals).transpose(0, 2, 3, 1)
    np.testing.assert_allclose(unit, normals(z), atol=1e-13, rtol=0)
    # Normal residual on the actual 32 surfaces, independently evaluated at both candidate positions.
    phase = 2 * math.pi / n
    shifted, shiftv = motion(points, drive, phase)

    def residual(queries, velocities):
        values = []
        for p, v, u in zip(
            queries.reshape(-1, 3),
            velocities.reshape(-1, 3),
            unit.reshape(-1, 3),
            strict=True,
        ):
            total = [20.0, 0.0, 0.0] - v
            for grids, gs in [(a.zeta, a.gamma), (a.zeta_star, a.gamma_star)]:
                for g, c in zip(grids, gs, strict=True):
                    total += uvlmlib.get_induced_velocity_cpp(
                        SimpleNamespace(M=c.shape[0], N=c.shape[1]),
                        np.ascontiguousarray(g),
                        np.ascontiguousarray(c),
                        np.ascontiguousarray(p),
                        1e-5,
                    )
            values.append(abs(float(total @ u)))
        return np.array(values).reshape(2, 2, 8)

    rc = residual(centers(z), centers(vel))
    ru = residual(shifted, shiftv)
    assert rc.max() < 1e-12 and ru[:, 0].max() < 1e-12 and ru[:, 1].max() > 1e-8
    return {
        "drive": DRIVES[drive],
        "steps": n,
        "kmin": kmin,
        "kmax": kmax,
        "release_error": error,
        "copy_error": copy_error,
        "center_max": float(rc.max()),
        "first_max": float(ru[:, 0].max()),
        "aft_max": float(ru[:, 1].max()),
    }


def main(path):
    assert version("ic-sharpy") == "2.4"
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == SHA
    doc = json.loads(data)
    assert doc["motions"] == DRIVES and doc["omega_rad_s"] == OMEGA
    ref = doc["records"][0]
    assert ref["case"] == [0, 2, 8]
    grid, pts = geometry()
    ev = np.max(abs(grid - ref["vertices_m"]))
    ep = np.max(abs(pts.reshape(-1, 3) - ref["collocation_m"]))
    assert max(ev, ep) < 1e-13
    np.testing.assert_allclose(
        normals(grid).reshape(-1, 3), ref["normals"], rtol=0, atol=1e-13
    )
    gap = pts - centers(grid)
    assert np.max(abs(gap[:, 0])) < 1e-13 and np.max(abs(gap[..., 1:])) < 1e-13
    np.testing.assert_allclose(
        gap[:, 1, :, 0], np.diff(pts[..., 0], axis=1)[:, 0] / 8, rtol=0, atol=1e-13
    )
    rhs = np.array(ref["rhs"])
    expected = rhs[..., 0] + 1j * rhs[..., 1]
    measured = np.column_stack([tangent(grid, pts, d) for d in range(4)])
    diff = np.abs(measured - expected)
    assert np.max(diff) < 1e-9
    for drive in (1, 3):
        wrong = tangent(grid, pts, drive, PIVOTS[::-1])
        assert np.max(abs(wrong - expected[:, drive])) > 1
    assert np.max(abs(measured[:, [2, 3, 0, 1]] - expected)) > 1
    checks = [check_native(grid, pts, d, n) for d in range(4) for n in (64, 128)]
    print(
        json.dumps(
            {
                "vertex_max": float(ev),
                "point_max": float(ep),
                "gap_m": gap[:, 1, :, 0].tolist(),
                "rhs_error_max": diff.max(axis=0).tolist(),
                "native": checks,
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main(Path(sys.argv[1]))
