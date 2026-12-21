"""Reference for the curved, clamped isotropic plate in g2.vibration."""

import json
import platform

import numpy as np
import scipy
import skfem as fem
from scipy.sparse.linalg import eigsh
from skfem.helpers import dot
from skfem.models.elasticity import linear_elasticity


@fem.BilinearForm
def inertia(u, v, w):
    return 2700 * dot(u, v)


@fem.LinearForm
def traction(v, w):
    return v[2] / (0.5 * 0.05)


def response(nx, ny, nz):
    grid = fem.MeshHex2.from_mesh(
        fem.MeshHex.init_tensor(
            np.linspace(0, 0.5, nx + 1),
            np.linspace(0, 1, ny + 1),
            np.linspace(-0.025, 0.025, nz + 1),
        )
    )
    grid.doflocs[2] += 0.1 * grid.doflocs[1] ** 2
    element = fem.ElementVector(fem.ElementHex2())
    basis = fem.Basis(grid, element, intorder=9)
    end = grid.facets_satisfying(lambda x: np.isclose(x[1], 1))
    face = fem.FacetBasis(grid, element, facets=end, intorder=9)
    k = fem.asm(linear_elasticity(Lambda=4e7, Mu=4e7), basis)
    m = fem.asm(inertia, basis)
    f = fem.asm(traction, face)
    free = basis.complement_dofs(basis.get_dofs(lambda x: np.isclose(x[1], 0)))
    a = k[free][:, free]
    b = m[free][:, free]
    u = np.zeros_like(f)
    u[free] = scipy.sparse.linalg.spsolve(a, f[free])
    z = basis.split_indices()[2]
    (tip,) = z[np.all(np.isclose(basis.doflocs[:, z], [[0.25], [1], [0.1]]), axis=0)]
    lam, modes = eigsh(a, k=3, M=b, sigma=0, v0=np.random.default_rng(11).normal(size=len(free)))
    residual = a @ modes - (b @ modes) * lam
    error = np.linalg.norm(residual, axis=0) / np.linalg.norm(a @ modes, axis=0)
    if not (np.all(error < 1e-6) and abs(f[z].sum() - 1) < 1e-10 and np.all(lam > 0)):
        raise ValueError(error)
    # Center of the first element at the root and the leading edge.
    point = fem.Basis(grid, element, quadrature=(np.full((3, 1), 0.5), np.ones(1)))
    locations = point.global_coordinates()[:, :, 0]
    (index,) = np.flatnonzero(
        np.all(
            np.isclose(
                locations, [[0.25 / nx], [0.5 / ny], [-0.025 + 0.025 / nz + 0.1 * (0.5 / ny) ** 2]]
            ),
            axis=0,
        )
    )
    grad = point.interpolate(u).grad[:, :, index, 0]
    stress = 4e7 * (grad + grad.T + np.trace(grad) * np.eye(3))
    return {
        "mesh": [nx, ny, nz],
        "tip_m_per_N": float(u[tip]),
        "stress_Pa_per_N": stress.tolist(),
        "Hz": (np.sqrt(lam) / (2 * np.pi)).tolist(),
        "residual": error.tolist(),
    }


print(
    json.dumps(
        {
            "python": platform.python_version(),
            "skfem": fem.__version__,
            "numpy": np.__version__,
            "scipy": scipy.__version__,
            "results": [
                response(*n)
                for n in [
                    (1, 2, 1),
                    (2, 4, 1),
                    (4, 8, 1),
                    (6, 12, 2),
                    (6, 12, 1),
                    (8, 16, 1),
                    (8, 16, 2),
                    (16, 32, 2),
                ]
            ],
        },
        indent=2,
        allow_nan=False,
    )
)
