"""Finite-motion projection, including the convective acceleration."""

from unittest.mock import patch

import numpy as np
import probe
from geometry import mv, tr
from motion import closed
from points import extrapolate


def paths(chain, q, t):
    with patch.object(probe, "timeline", lambda: t):
        return probe.paths(chain, q)


def check(g, m, u, poses):
    reference = probe.sample(g, m, u, poses)
    i = g.row[0]
    base, _ = closed(g, np.zeros(3))
    r = tr(base[:, :3, :3])
    arm = mv(
        r[:, None], g.p[:, None] + g.n[:, None] * (m.d * 0.001)[:, None] - base[:, None, :3, 3]
    )
    values = {}
    for k, (_, _, p, rot) in poses.items():
        values[k] = p[i, g.station, None] + mv(rot[i, g.station, None], arm)
    vel, acc = extrapolate(values)
    offset = 6 if i == 0 else 12
    position = g.shape[:, :3] @ u[offset:].reshape(-1, 12)
    skin = m.basis @ position.reshape(len(g.t), 3, 3, 4).transpose(3, 0, 1, 2)
    skin[0] = vel
    reference["bias"] = np.einsum("jnzi,nzi,nz->j", skin[:3], acc, 1600 * m.vol)
    return reference
