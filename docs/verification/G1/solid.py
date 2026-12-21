"""Independent small-displacement, three-dimensional solid cantilever calculation."""

import json
import platform

import numpy as np
import scipy
import skfem as fem
from skfem.models.elasticity import linear_elasticity

width, length, young, shear = 0.5, 1.0, 1e8, 1.0


def solid(h, nx, ny, nz):
    mesh = fem.MeshHex.init_tensor(
        np.linspace(0, width, nx + 1),
        np.linspace(0, length, ny + 1),
        np.linspace(-h / 2, h / 2, nz + 1),
    )
    element = fem.ElementVector(fem.ElementHex2())
    basis = fem.Basis(mesh, element, intorder=5)
    root = basis.get_dofs(lambda x: np.isclose(x[1], 0)).all()
    end = mesh.facets_satisfying(lambda x: np.isclose(x[1], length))
    face = fem.FacetBasis(mesh, element, facets=end, intorder=5)
    # Isotropic solid, Poisson ratio zero.
    stiffness = fem.asm(linear_elasticity(Lambda=0.0, Mu=young / 2), basis)

    @fem.LinearForm
    def traction(v, w):
        return shear * v[2] / (width * h)

    f = fem.asm(traction, face)
    u = fem.solve(*fem.condense(stiffness, f, D=root))
    residual = stiffness @ u - f
    z = basis.split_indices()[2]
    (tip,) = z[np.all(np.isclose(basis.doflocs[:, z], [[width / 2], [length], [0]]), axis=0)]
    root_z = np.intersect1d(root, z)
    reaction = residual[root_z].sum()
    free = np.max(np.abs(np.delete(residual, root)))
    if not (abs(f[z].sum() - shear) < 1e-10 and abs(reaction + shear) < 1e-4 and free < 1e-4):
        raise ValueError((h, ny, reaction, free))
    return {
        "thickness_m": h,
        "mesh": [nx, ny, nz],
        "dofs": int(basis.N),
        "tip_z_m": float(u[tip]),
        "reaction_z_N": float(reaction),
        "max_free_residual_N": float(free),
        "tip_ratio": float(u[tip] * young * width * h**3 / (4 * length**3 * shear)),
    }


if __name__ == "__main__":
    data = {
        "python": platform.python_version(),
        "scikit-fem": fem.__version__,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "results": [
            solid(h, *mesh)
            for h in (0.02, 0.002)
            for mesh in ((1, 2, 1), (1, 8, 1), (2, 16, 2), (2, 32, 2), (2, 64, 2))
        ],
    }
    print(json.dumps(data, indent=2, allow_nan=False))
