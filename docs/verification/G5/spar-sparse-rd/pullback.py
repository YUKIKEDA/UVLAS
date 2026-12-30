"""Differentiate all beam columns and form the local material tensors."""

from types import SimpleNamespace

import element
import numpy as np
from analytic import voigt
from geometry import E, F, generators, mv, tr
from mechanics import LAW
from mesh import ORDER
from motion import closed, product
from numpy.polynomial.legendre import leggauss


def timeline():
    x = (1 + leggauss(ORDER)[0]) / 4
    return np.r_[x, 0.5 + x]


def series(chain):
    left, log = element.interpolate(chain)
    pose = element.pose(left, log, timeline())
    return pose, product(pose, log[:, :, :, None])


def linearize(g, series_data):
    i = g.row[0]
    base, _ = closed(g, np.zeros(3))
    r = tr(base[:, :3, :3])
    a = mv(r, g.p - base[:, :3, 3])
    b = 0.001 * mv(r, g.n)
    log = generators(np.zeros(3), 1)[i]
    at = mv(r, g.pt) - a @ log[:3, :3].T - log[:3, 3]
    bt = 0.001 * mv(r, g.nt) - b @ log[:3, :3].T
    aw = mv(r, g.pw)
    bw = 0.001 * mv(r, g.nw)
    arm = np.zeros((len(a), 4, 9))
    arm[:, 3, 0] = 1
    arm[:, :3] = np.stack([a, b, b * 0, at, bt, b * 0, aw, bw, b * 0], axis=-1)
    pose, velocity = (q[:, :, i][:, :, g.station] for q in series_data)
    f = pose @ arm
    f[:, :, :, :, 3:5] += velocity @ arm[:, :, :2]
    return f[0, 0], f[1, :12], f[2]


def material(g):
    z, weight = leggauss(3)
    d = ((np.arange(8)[:, None] + (1 + z) / 2) / 8).ravel()
    a = np.repeat(np.deg2rad([0, 45, -45, 90, 90, -45, 45, 0]), len(z))
    rot = np.broadcast_to(E, (len(a), 3, 3)).copy()
    rot[:, 0, 0] = rot[:, 1, 1] = np.cos(a)
    rot[:, 1, 0] = np.sin(a)
    rot[:, 0, 1] = -np.sin(a)
    frame = g.axes[:, None] @ rot
    depth = 0.001 * d[:, None]
    jac = np.stack(
        [
            g.pt[:, None] + g.nt[:, None] * depth,
            g.pw[:, None] + g.nw[:, None] * depth,
            np.broadcast_to(g.n[:, None], frame.shape[:-1]),
        ],
        axis=-1,
    )
    vol = g.area[:, None] * np.tile(weight, 8) * 0.0000625 * np.linalg.det(jac)
    if vol.min() <= 0:
        raise ValueError("orientation")
    pull = np.linalg.solve(jac, frame)
    basis = np.column_stack([1 + 0 * d, d, d * d])
    grad = np.zeros((len(d), 9, 3))
    grad[:, 3:6, 0] = grad[:, 6:, 1] = basis
    grad[:, 1, 2] = 1000
    grad[:, 2, 2] = 2000 * d
    return SimpleNamespace(vol=vol, d=d, basis=basis, grad=grad @ pull, frame=frame, pull=pull)


def local_tensors(g, m, x):
    f = x[:, None] @ m.grad
    det = np.linalg.det(f)
    strain = voigt(tr(f) @ f - E) / 2
    s = (strain @ LAW) * m.vol[..., None]
    energy = (strain * s).sum() / 2
    stress = s[..., [[0, 5, 4], [5, 1, 3], [4, 3, 2]]]
    grad = (f @ stress @ tr(m.grad)).sum(axis=1)
    shape = voigt(f[:, :, :, None, :, None] * m.grad[:, :, None, :, None, :]).reshape(
        len(x), len(m.d), 27, 6
    )
    tangent = ((shape @ LAW) @ tr(shape) * m.vol[:, :, None, None]).sum(axis=1)
    geom = (m.grad @ stress @ tr(m.grad)).sum(axis=1)
    mass = np.zeros_like(geom)
    mass[:, :3, :3] = tr(m.basis) @ (m.vol[:, :, None] * 1600 * m.basis)
    load = np.zeros_like(x)
    load[:, :, :3] = F[:, None] * mass[:, None, 0, :3]
    work = (load * x).sum()
    for j in range(3):
        tangent[:, 9 * j : 9 * j + 9, 9 * j : 9 * j + 9] += geom
    return energy, work, grad, load, tangent, mass, float(det.min())


def polar(d2, grad):
    y = np.einsum("knij,nij->k", d2, grad)
    m = np.diag(y[:12])
    i, j = element.PAIRS
    m[i, j] = m[j, i] = (y[12:] - y[i] - y[j]) / 2
    return m


def assemble(g, m, jet, q):
    x, dx, d2 = linearize(g, jet)
    offset = 6 if g.row[0] == 0 else 12
    n = 3 * len(g.ids)
    modes = np.zeros((len(x), 3, 9, n))
    modes[:, :, :, :offset] = dx[12 - offset :].transpose(1, 2, 3, 0)
    for j in range(3):
        modes[:, j, :, offset + j :: 3] = g.shape
    field = modes.reshape(len(x), 27, n)
    x += (field @ q[:, 3]).reshape(x.shape)
    energy, work, grad, load, op, mass, det = local_tensors(g, m, x)
    flat = field.reshape(-1, n)
    k = flat.T @ (op @ field).reshape(-1, n)
    k[:offset, :offset] += polar(d2, grad)[12 - offset :, 12 - offset :]
    inertia = (mass[:, None] @ modes).reshape(-1, n)
    matrix = flat.T @ inertia
    forces = flat.T @ np.stack([grad.ravel(), load.ravel()], axis=-1)
    return SimpleNamespace(
        energy=energy,
        work=work,
        det=det,
        k=k,
        mass=matrix,
        forces=forces,
        ext=polar(d2, load)[12 - offset :, 12 - offset :],
        weight=m.vol.sum() * 1600,
    )
