"""Compare production beam forces to a power series in the relative SE(3) transform."""

import os
from pathlib import Path

import element
import nodal
import numpy as np
from capture import beam
from pressure import H, frames
from surface_load import ACC
from trace_field import interpolants


def twist(log):
    return np.concatenate([log[..., :3, 3], log[..., [2, 0, 1], [1, 2, 0]]], axis=-1)


def spar(state):
    ref, length, s, _ = beam(Path(os.environ["BUILD"]) / "plate-inputs/five")
    chain, d, _ = frames(*state.T)
    acceleration = np.zeros((17, 6))
    acceleration[:, 2] = ACC
    _, ends, _ = nodal.evaluate(
        Path(os.environ["ASSEMBLY"]) / "nodal", ref, chain, length, s, v=d, a=acceleration
    )
    gravity = np.zeros((96, 4))
    internal = np.zeros((96, 4))
    gravity[:, 0] = ends[:, 3]
    internal[:, :2] = ends[:, :2]
    b, h = s["sides"]
    e = s["young"]
    g = e / (2 * (1 + s["poisson"]))
    y, z = s["effective_shear"]
    k = np.array([e * b * h, g * y, g * z, g * s["torsion"], e * b * h**3 / 12, e * h * b**3 / 12])
    initial = twist(element.interpolate(ref)[1][0, 0])
    for row, (now, probe, rot) in enumerate(interpolants(state)):
        ids = slice(6 * max(0, row - 1), 6 * (row + 1))
        n = 12 if row else 6
        eps = twist(probe[1][:, :, row])
        force = rot.T @ (eps[1] @ (k * (eps[0, 0] - initial[row]) / length[row]))
        internal[ids, 2:] += np.column_stack([force.real, force.imag / H])[-n:]

        def center(pair, order, row=row):
            t, w = np.polynomial.legendre.leggauss(order)
            pose = element.pose(
                pair[0][:, :, row : row + 1], pair[1][:, :, row : row + 1], (t + 1) / 2
            )
            return pose[:, :, 0, :, 2, 3] @ (w / 2) * (ACC * length[row] * b * h * s["density"])

        check = rot.T @ center(probe, 10)[1]
        second = center(now, 8)[2]
        hess = (second[13:] - second[:12] - second[12]) / 2
        gravity[ids, 1:] += np.column_stack([hess, check.real, check.imag / H])[-n:]
    return internal, gravity
