"""Exercise the PG/auxiliary mass block with a fixed-sign thickness product."""

import json
from unittest.mock import patch

import mass
import mesh
import numpy as np
import sparse_wing
from numpy.polynomial.legendre import leggauss
from scipy.sparse import bsr_matrix, coo_matrix


def exact_depth():
    t, _, dm = mass.points((16, 16, 3), mass.material)
    hat = np.minimum(1, np.arange(16)[:, None] + t)
    d = (leggauss(3)[0] + 1) / 2
    values = dm.reshape(16, 16, 3, 16).sum(axis=-1)
    return 1e-6 * np.sum((values @ (d**3 - d**2)) * hat**2)


def project():
    maps = []
    blocks = []

    def conversion(*args, **kwargs):
        result = coo_matrix(*args, **kwargs)
        maps.append(result.tocsr())
        return result

    def matrix(*args, **kwargs):
        result = bsr_matrix(*args, **kwargs)
        blocks.append(result)
        return result

    with (
        patch.object(mesh, "coo_matrix", conversion),
        patch.object(sparse_wing, "bsr_matrix", matrix),
    ):
        check = sparse_wing.run()
    if not check["verified"] or len(maps) != 1 or len(blocks) != 2:
        raise ValueError("assembly not reproduced")
    values = np.zeros((12576, 3, 2))
    values[mesh.MISSING, 0, 0] = 1
    values[mesh.SKIN[1:, :, 1], 0, 1] = np.minimum(1, np.arange(1, 129) / 8)[:, None]
    p, z = (maps[0] @ values.reshape(12576, 6)).reshape(-1, 2).T
    return p @ (blocks[0] @ z), z @ (blocks[0] @ p)


def run():
    expected = exact_depth()
    actual = np.array(project())
    tol = 1e-9 + 1e-5 * abs(expected)
    ratio = max(abs(actual - expected)) / tol
    omitted = abs(expected) / tol
    return {
        "reference": expected,
        "projected": actual.tolist(),
        "ratio": ratio,
        "omitted": omitted,
        "verified": bool(ratio <= 1 and omitted > 1),
    }


if __name__ == "__main__":
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not result["verified"])
