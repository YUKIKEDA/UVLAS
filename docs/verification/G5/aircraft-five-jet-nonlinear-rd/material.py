"""Integrate finite strain, internal force and one tangent action in the full laminate."""

import os
from pathlib import Path

import jets
import numpy as np
from pressure import H

OUT = Path(os.environ["JET_NONLINEAR"])
EYE = np.eye(3)
PAIR = jets.INDEX
INDEX = [[0, 5, 4], [5, 1, 3], [4, 3, 2]]
D, W, ANG = jets.depth(7)
ROT = np.broadcast_to(EYE, (len(D), 3, 3)).copy()
ROT[:, 0, 0] = ROT[:, 1, 1] = np.cos(ANG)
ROT[:, 0, 1] = -np.sin(ANG)
ROT[:, 1, 0] = np.sin(ANG)
MOD = jets.MATERIAL
e = MOD["young"]
s = np.diag(1 / np.array([*e, *MOD["shear"]]))
for (i, j), nu in zip([(0, 1), (0, 2), (1, 2)], MOD["poisson"], strict=True):
    s[i, j] = s[j, i] = -nu / e[i]
COMPLIANCE = np.linalg.inv(s)


def tr(a):
    return a.swapaxes(-1, -2)


def strain(A):
    return ((A + tr(A)) * 0.5)[..., PAIR[0], PAIR[1]] * np.array([1, 1, 1, 2, 2, 2])


def integrate(g, fields, h):
    axes = np.stack([g.pt, g.pw, g.n], axis=-1).astype(float)
    rate = np.stack([g.nt, g.nw, 0 * g.n], axis=-1).astype(float)
    jac = axes[:, None] + h * D[:, None, None] * rate[:, None]
    ey = EYE[1] - axes[:, :, 2] * axes[:, 1, 2, None]
    ey /= np.linalg.norm(ey, axis=1)[:, None]
    frame = np.stack([ey, np.cross(axes[:, :, 2], ey), axes[:, :, 2]], axis=-1)[:, None] @ ROT
    pull = np.linalg.inv(jac) @ frame
    grad = np.zeros((len(D), 9, 3))
    grad[:, 3:6, 0] = grad[:, 6:, 1] = np.column_stack([1 + 0 * D, D, D * D])
    grad[:, 1, 2] = 1 / h
    grad[:, 2, 2] = 2 * D / h
    transform = grad @ pull
    dv = np.asarray(g.area[:, None] * np.linalg.det(jac) * (1000 * h * W), float)
    assert np.min(dv) > 0

    def flux(v):
        return (v @ tr(transform)).sum(axis=1)

    x, d, probe = fields
    delta = x[:, None] @ transform
    f = frame + delta
    det = np.linalg.det(f)
    assert np.min(det) > 0
    du = d[:, None] @ transform
    green = strain(tr(frame + delta / 2) @ delta)
    ds = strain(tr(f) @ du)
    stress = (green @ jets.LAW) * dv[..., None]
    energy = np.sum(stress * green) / 2
    a = stress[..., INDEX]
    b = ((ds @ jets.LAW) * dv[..., None])[..., INDEX]
    force = flux(f @ a)
    geometric = flux(du @ a)
    tangent = flux(f @ b) + geometric
    # Independent full deformation products, with no complex conjugation.
    v = frame + probe[:, None] @ transform
    green = ((tr(v) @ v - EYE) / 2)[..., PAIR[0], PAIR[1]] * np.array([1, 1, 1, 2, 2, 2])
    stress = (green @ COMPLIANCE) * dv[..., None]
    work = np.sum(stress * green).imag / (2 * H)
    check = flux(v @ stress[..., INDEX])
    return (
        np.stack([force, tangent, check.real, check.imag / H, geometric], axis=-1),
        np.array([energy, work]),
        float(np.min(det)),
    )
