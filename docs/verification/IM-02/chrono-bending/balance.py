"""Accumulate nodal residuals in the current configuration for the Chrono grid study."""

import json
from pathlib import Path

import numpy as np
import pychrono as ch


def xyz(v):
    return np.array([v.x, v.y, v.z])


def diagnose(mesh, nodes, n, origin, support, expected, centroid, path):
    internal = np.zeros((n + 1, n + 1, 6))
    for j in range(n):
        for i in range(n):
            fi = ch.ChVectorDynamicd(24)
            mesh.GetElement(n * j + i).ComputeInternalForces(fi)
            for k, (a, b) in enumerate(((i, j), (i + 1, j), (i + 1, j + 1), (i, j + 1))):
                internal[a, b] += [fi[6 * k + t] for t in range(6)]
    residual = np.zeros_like(internal)
    for (i, j), node in nodes.items():
        force = internal[i, j, :3] + xyz(node.GetForce())
        residual[i, j, :3] = force
        residual[i, j, 3:] = np.cross(xyz(node.GetPos()) - origin, force) + np.cross(
            xyz(node.GetSlope1()), internal[i, j, 3:]
        )
    applied = np.r_[expected, np.cross(centroid - origin, expected)]
    defect = support - applied
    clamp = residual[0].sum(axis=0)
    free = residual[1:].sum(axis=(0, 1))
    assert np.max(abs(clamp + support)) < 1e-20
    assert np.max(abs(defect - free)) < 1e-20
    key = np.unravel_index(np.argmax(abs(residual[1:, :, 4])), (n, n + 1))
    peak = (int(key[0]) + 1, int(key[1]))
    data = dict(
        n=n,
        defect=defect.tolist(),
        free=free.tolist(),
        peak=peak,
        peak_y=float(residual[peak][4]),
        abs_sum_y=float(abs(residual[1:, :, 4]).sum()),
        closure=float(np.max(abs(defect - free))),
    )
    Path(path).write_text(json.dumps(data, indent=2) + "\n")
