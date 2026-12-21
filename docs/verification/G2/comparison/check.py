"""Recompute independent comparison controls without calling UVLAS."""

import hashlib
import json
import sys
from importlib import import_module
from importlib.metadata import version
from itertools import product
from pathlib import Path

import numpy as np
import skfem as fem
from scipy.sparse.linalg import spsolve
from skfem.models.elasticity import linear_elasticity

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def verify_inputs(root):
    for path, digest in json.loads((HERE / "inputs.json").read_text()).items():
        if hashlib.sha256((root / path).read_bytes()).hexdigest() != digest:
            raise ValueError(f"input changed: {path}")
    for spec in (HERE / "requirements.txt").read_text().splitlines():
        name, pin = spec.split("==")
        if version(name) != pin:
            raise ValueError(f"expected {spec}")


def solid(n, order):
    mesh = fem.MeshHex2.from_mesh(
        fem.MeshHex.init_tensor(
            np.linspace(0, 0.5, n + 1),
            np.linspace(0, 1, 2 * n + 1),
            np.linspace(-0.025, 0.025, n + 1),
        )
    )
    element = fem.ElementVector(fem.ElementHex2())
    basis = fem.Basis(mesh, element, intorder=order)
    end = mesh.facets_satisfying(lambda x: x[1] == 1)
    face = fem.FacetBasis(mesh, element, facets=end, intorder=order)

    @fem.LinearForm
    def traction(v, w):
        return 1000 * (1 + w.x[2] / 0.025) * v[1]

    stiffness = fem.asm(linear_elasticity(Lambda=0.0, Mu=5e7), basis)
    load = fem.asm(traction, face)
    fixed = basis.get_dofs(lambda x: x[1] == 0).flatten()
    free = basis.complement_dofs(fixed)
    u = np.zeros_like(load)
    u[free] = spsolve(stiffness[free][:, free], load[free])
    _, iy, iz = basis.split_indices()
    y, z = basis.doflocs[1:]
    exact = np.zeros_like(u)
    exact[iy] = (1e-5 + 4e-4 * z[iy]) * y[iy]
    exact[iz] = -2e-4 * y[iz] ** 2
    reaction = np.zeros_like(u)
    reaction[fixed] = (stiffness @ u - load)[fixed]
    errors = {
        "u": np.max(abs(u - exact)) / 2e-4,
        "energy": abs((u @ load / 2) / (1 / 6000) - 1),
        "Fy": abs(reaction[iy].sum() / (-25) - 1),
        "Mx": abs((-z[iy] @ reaction[iy]) / (5 / 24) - 1),
        "residual": np.linalg.norm((stiffness @ u - load)[free]) / np.linalg.norm(load[free]),
    }
    if not all(e < 1e-9 for e in errors.values()):
        raise ValueError((n, order, errors))
    return errors


def wing(m, n, d):
    # The frozen R&D constructor is the sole definition of the benchmark wing.
    run = import_module("probe_aerosandbox_reference").run

    a, _, _, _ = run(m, n, d)
    left, right = a.left_vortex_vertices, a.right_vortex_vertices
    strengths = a.vortex_strengths / np.sin(np.deg2rad(1))
    lift = 24 * strengths * (right - left)[:, 1]
    moment = (0.375 - (left + right)[:, 0] / 2) @ lift
    edges = np.linspace(-4, 4, 21)
    # Difference of cumulative lift, independently of the old overlap loop.
    portion = np.clip((edges[:, None] - left[:, 1]) / (right - left)[:, 1], 0, 1)
    bands = np.diff(portion @ lift)
    if (
        not np.isfinite(moment)
        or not np.all(bands > 0)
        or not np.allclose(bands, bands[::-1], rtol=1e-10, atol=0)
    ):
        raise ValueError((d, m, n, bands))
    np.testing.assert_allclose(bands.sum(), lift.sum(), rtol=1e-12, atol=0)
    return [float(lift.sum()), float(moment), *bands.tolist()]


def audit():
    path = ROOT / "rd/aero/unsteady-reference/records/high-frequency-final-result.json"
    rows = json.loads(path.read_bytes())["records"]
    expected = set(product([0.05, 0.2, 0.8], ["heave", "pitch"], ["Fz", "My"]))
    indicators = []
    for row in rows:
        expected.remove((row["k"], row["motion"], row["observable"]))
        limit = complex(*row["reference_limit"])
        uncertainty = sum(row["absolute_uncertainty_components"].values())
        combined = (abs(complex(*row["candidate"]) - limit) + uncertainty) / abs(limit)
        np.testing.assert_allclose(combined, row["combined_relative_indicator"], rtol=1e-12, atol=0)
        indicators.append(combined)
    if expected or not all(x < 0.01 for x in indicators):
        raise ValueError((expected, indicators))
    return max(indicators)


if __name__ == "__main__":
    verify_inputs(ROOT)
    print("historical harmonic maximum", audit(), file=sys.stderr)
    for n, q in product([1, 2, 4], [5, 7, 9]):
        print(n, q, solid(n, q), file=sys.stderr)
    sys.path.insert(0, str(ROOT / "rd/aero/unsteady-reference/experiments"))
    results = {
        f"{d}-{m}-{n}": wing(m, n, d) for d in (0, 5) for m, n in ((4, 12), (4, 24), (8, 24))
    }
    expected_wing = json.loads((HERE / "wing.json").read_bytes())
    if results.keys() != expected_wing.keys():
        raise ValueError("wing series mismatch")
    for key, row in results.items():
        np.testing.assert_allclose(row, expected_wing[key], rtol=1e-10, atol=0)
    for d in (0, 5):
        for a, b in (("4-12", "4-24"), ("4-24", "8-24")):
            error = abs(np.asarray(results[f"{d}-{a}"]) / results[f"{d}-{b}"] - 1)
            print(d, a, b, *error[:2], max(error[2:]), file=sys.stderr)
    print(json.dumps(results, indent=2, allow_nan=False))
