"""Single-wing SHARPy kinematic heave test. Run with Python 3.11 and ic-sharpy 2.4."""

import csv
import hashlib
import json
import sys
from importlib.metadata import version
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from sharpy.aero.models.aerogrid import Aerogrid
from sharpy.aero.utils import uvlmlib
from sharpy.utils.datastructures import AeroTimeStepInfo

assert version("ic-sharpy") == "2.4"
data = Path(sys.argv[1]).read_bytes()
assert (
    hashlib.sha256(data).hexdigest()
    == "29b7cf5fd5301a0b4ebfc684e81b9cf70a90fa7305f34451a88e9da5cbd15878"
)
source = json.loads(data)
case = next(
    r
    for r in source["cases"]
    if (r["dihedral_degrees"], r["chord_panels"], r["span_panels"]) == (0, 2, 4)
)
grid = np.array(case["vertices_m"][:15]).reshape(3, 5, 3).transpose(2, 0, 1)
speed, k, chord, amplitude = 20.0, 0.2, 1.114285714285714, 0.001
steps = int(sys.argv[3]) if len(sys.argv) > 3 else 64
assert steps in (32, 64, 128)
omega = 2 * k * speed / chord
dt = 2 * np.pi / (omega * steps)
rows = int(np.ceil(128 / (speed * dt)))
a = AeroTimeStepInfo(
    np.array([[2, 4]], dtype=np.uint32), np.array([[rows, 4]], dtype=np.uint32)
)
a.u_ext[0][0] = speed
a.u_ext_star[0][0] = speed
a.zeta_star[0][:] = grid[:, -1:, :]
a.zeta_star[0][0] += speed * dt * np.arange(rows + 1)[:, None]
a.zeta_star[0][2] = amplitude
s = SimpleNamespace(for_vel=np.zeros(6), cga=lambda: np.eye(3))
opts = {
    "num_cores": 1,
    "convection_scheme": 2,
    "dt": dt,
    "iterative_solver": False,
    "iterative_tol": 1e-4,
    "iterative_precond": False,
    "cfl1": True,
    "vortex_radius": source["core_m"],
    "vortex_radius_wake_ind": source["core_m"],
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
history = []
loads = []
for i in range(11 * steps + 1):
    angle = 2 * np.pi * (i % steps) / steps
    h, v = amplitude * np.cos(angle), -amplitude * omega * np.sin(angle)
    a.zeta[0][:] = grid
    a.zeta[0][2] += h
    a.zeta_dot[0][2] = v
    a.forces[0].fill(0.0)
    uvlmlib.uvlm_solver(i, a, s, opts)
    Aerogrid.compute_gamma_dot(dt, a, history)
    if history:
        assert np.array_equal(a.gamma_dot[0], (a.gamma[0] - history[-1].gamma[0]) / dt)
    history = [SimpleNamespace(gamma=[a.gamma[0].copy()])]
    uvlmlib.uvlm_calculate_unsteady_forces(a, s, opts)

    def integrate(f):
        m = np.cross(a.zeta[0].T - np.array([0.375, 0.0, 0.0]), f[:3].T) + f[3:].T
        return [*f[:3].sum(axis=(1, 2)), *m.sum(axis=(0, 1))]

    loads.append(
        [
            i,
            i * dt,
            h,
            v,
            *integrate(a.forces[0]),
            *integrate(a.dynamic_forces[0]),
            *integrate(a.forces[0] + a.dynamic_forces[0]),
        ]
    )
print(rows, dt, np.min(a.zeta_star[0][0]), np.max(a.zeta_star[0][0]))
arr = np.array(loads)
assert np.isfinite(arr).all()
print(arr[-1])
for j in (18, 20):
    signal = arr[-steps - 1 : -1, j]
    assert max(abs(signal)) > 1e-8
    print(
        j,
        max(abs(signal - arr[-2 * steps - 1 : -steps - 1, j])),
        2 / steps * np.fft.fft(signal)[1] / amplitude,
    )
with Path(sys.argv[2]).open("x") as out:
    w = csv.writer(out, lineterminator="\n")
    w.writerow(
        ["step", "time_s", "heave_m", "velocity_m_s"]
        + [
            p + q
            for p in ("steady_", "dynamic_", "")
            for q in ("Fx_N", "Fy_N", "Fz_N", "Mx_Nm", "My_Nm", "Mz_Nm")
        ]
    )
    w.writerows(loads[-2 * steps - 1 :])
