"""Independent G2.2 patch: two curved Hex27 solids with prescribed displacement.

SI. z is the distance along the vertical axis from Z=0.1*y**2. The two
solids share z=-.005. Integrate their nodal forces separately, then project
by virtual work onto the three shell coefficients at the central surface
node. No equilibrium solve or recovery by extrapolation is involved.
"""

import json
import platform

import numpy as np
import scipy
import skfem as fem
from skfem.helpers import ddot
from skfem.models.elasticity import lame_parameters, linear_stress


@fem.LinearForm
def internal(v, w):
    return ddot(w.first_piola, v.grad)


def response(lower, upper, young, poisson, eigenstrain, *, amplitude):
    grid = fem.MeshHex2.from_mesh(
        fem.MeshHex.init_tensor(
            np.array([0.0, 0.5]), np.array([0.0, 1.0]), np.array([lower, upper])
        )
    )
    grid.doflocs[2] += 0.1 * grid.doflocs[1] ** 2
    element = fem.ElementVector(fem.ElementHex2())
    basis = fem.Basis(grid, element, intorder=13)
    x, y, height = basis.doflocs
    z = height - 0.1 * y**2
    fields = (
        0.003 * x * y + 0.004 * z,
        0.002 * y**2 - 0.006 * z * y,
        0.005 * y * (1 - y) + 0.001 * x + 0.04 * z**2,
    )
    u = np.zeros(basis.N)
    for ids, field in zip(basis.split_indices(), fields, strict=True):
        u[ids] = amplitude * field[ids]

    constitutive = linear_stress(*lame_parameters(young, poisson))

    def evaluate(points):
        # Rotate the prescribed strain into the reference Cartesian frame.
        slope = 0.2 * points.global_coordinates()[1]
        cosine = 1 / np.sqrt(1 + slope**2)
        sine = slope * cosine
        axes = np.zeros((3, 3, *slope.shape))
        axes[0, 0] = 1.0
        axes[1, 1] = axes[2, 2] = cosine
        axes[2, 1] = sine
        axes[1, 2] = -sine
        initial = np.einsum("ij...,jk,lk...->il...", axes, eigenstrain, axes)
        identity = np.eye(3)[:, :, None, None]
        f = identity + points.interpolate(u).grad
        strain = 0.5 * (np.einsum("ij...,ik...->jk...", f, f) - identity) - initial
        return f, strain, constitutive(strain)

    f, strain, stress = evaluate(basis)
    energy = 0.5 * np.sum(ddot(strain, stress) * basis.dx)
    piola = np.einsum("ij...,jk...->ik...", f, stress)
    force = fem.asm(internal, basis, first_piola=piola)
    center = np.zeros((3, 3))
    for j, ids in enumerate(basis.split_indices()):
        keep = ids[np.isclose(x[ids], 0.25) & np.isclose(y[ids], 0.5)]
        if len(keep) != 3 or abs(force[ids].sum()) > 1e-8:
            raise ValueError("Hex27 force projection")
        center[:, j] = np.vander(z[keep] / 0.025, 3, increasing=True).T @ force[keep]

    # Find the common face without relying on the orientation of the mesh.
    faces = np.repeat(np.eye(3), 2, axis=1) * np.tile([-0.5, 0.5], 3) + 0.5
    points = fem.Basis(grid, element, quadrature=(faces, np.ones(6)))
    locations = points.global_coordinates()[:, 0, :]
    (index,) = np.flatnonzero(np.all(np.isclose(locations, [[0.25], [0.5], [0.02]]), axis=0))
    return energy, center, evaluate(points)[2][:, :, 0, index]


def run(amplitude):
    below = response(
        -0.025,
        -0.005,
        1e8,
        0.25,
        [[0.001, -0.0002, 0.0003], [-0.0002, 0.002, 0.0004], [0.0003, 0.0004, -0.001]],
        amplitude=amplitude,
    )
    above = response(
        -0.005,
        0.025,
        1.8e8,
        0.2,
        [[-0.0008, 0.0005, -0.0006], [0.0005, 0.0012, 0.0007], [-0.0006, 0.0007, 0.0018]],
        amplitude=amplitude,
    )
    return {
        "displacement_scale": amplitude,
        "energy_J": float(below[0] + above[0]),
        "center_r_d_b_N": (below[1] + above[1]).tolist(),
        "interface_second_piola_Pa": [below[2].tolist(), above[2].tolist()],
    }


print(
    json.dumps(
        {
            "python": platform.python_version(),
            "skfem": fem.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "results": [run(0), run(1)],
        },
        indent=2,
        allow_nan=False,
    )
)
