"""Second variation of a chain of SE(3) segments and Rodrigues comparison."""

import numpy as np
from geometry import NODES, D, E, generators, mv, tr


def product(a, b):
    return np.stack(
        [a[0] @ b[0], a[1] @ b[0] + a[0] @ b[1], a[2] @ b[0] + 2 * a[1] @ b[1] + a[0] @ b[2]]
    )


def jets(grid, q, d):
    row, t = grid.row, grid.t
    a = generators(q, 1)
    k = np.stack([a, generators(d, 0), np.zeros_like(a)])
    power = np.zeros_like(k)
    power[0] = np.eye(4)
    end = power.copy()
    value = power[:, row].copy()
    for j in range(1, 13):
        power = product(power, k) / j
        end += power
        value += power[:, row] * t[None, :, None, None] ** j
    start = np.zeros_like(k)
    start[0, 0] = NODES[0]
    for j in range(1, 16):
        start[:, j] = product(start[:, j - 1], end[:, j - 1])
    pose = product(start[:, row], value)
    return pose, product(pose, k[:, row])


def rodrigues(g, t):
    m = g[:, :3, :3]
    v = g[:, :3, 3]
    theta = np.linalg.norm(m[:, :, 2], axis=1)[:, None, None] * t[:, None, None]
    sinc = np.sinc(theta / np.pi)
    half = np.sinc(theta / (2 * np.pi)) ** 2 / 2
    u = t[:, None, None] * m
    second = u @ u
    p = np.broadcast_to(np.eye(4), g.shape).copy()
    p[:, :3, :3] = E + sinc * u + half * second
    # Integral coefficient (1-sinc(theta))/theta^2 has limit 1/6.
    c = np.divide(1 - sinc, theta**2, out=np.full_like(theta, 1 / 6), where=theta != 0)
    p[:, :3, 3] = t[:, None] * mv(E + half * u + c * second, v)
    return p


def closed(grid, q, reset=False):
    row, t = grid.row, grid.t
    g = generators(q, 1)
    end = rodrigues(g, np.ones(16))
    start = NODES[:-1].copy()
    if not reset:
        for j in range(1, 16):
            start[j] = start[j - 1] @ end[j - 1]
    current = start[row] @ rodrigues(g[row], t)
    return current, current @ g[row]


def prepare(grid):
    pose, dp = closed(grid, np.zeros(3))
    r = tr(pose[:, :3, :3])
    grid.eta = mv(r, grid.p - pose[:, :3, 3])
    grid.etaw = mv(r, grid.pw)
    grid.etat = mv(r, grid.pt - dp[:, :3, 3] - mv(dp[:, :3, :3], grid.eta))
    return grid


def apply(grid, pose, dp, base):
    r = pose[:, :3, :3]
    b = pose[:, :3, 3] + mv(r, grid.eta)
    bt = dp[:, :3, 3] + mv(dp[:, :3, :3], grid.eta) + mv(r, grid.etat)
    bw = mv(r, grid.etaw)
    shift = b - base * grid.p
    return np.stack(
        (
            grid.chi * shift,
            grid.chi * (bt - base * grid.pt),
            grid.chi * (bw - base * grid.pw) + grid.slope * shift,
        ),
        axis=-1,
    )


def response(grid, q):
    pose, dp = jets(grid, q, D)
    x, v, a = (apply(grid, pose[i], dp[i], int(i == 0)) for i in range(3))
    modes = []
    for d in E:
        rp, drp = jets(grid, q, d)
        modes.append(apply(grid, rp[1], drp[1], 0)[:, :, 0])
    return x, v, a, np.stack(modes, axis=-1)


def reference(grid, q):
    pose, dp = closed(grid, q)
    r = pose[:, :3, :3]
    shift = pose[:, :3, 3] + mv(r, grid.eta) - grid.p
    bt = dp[:, :3, 3] + mv(dp[:, :3, :3], grid.eta) + mv(r, grid.etat)
    u = np.minimum(1, (0.006 - abs(grid.w)) / 0.004)[:, None]
    c = u**3 * (10 - 15 * u + 6 * u * u)
    dc = -7500 * np.sign(grid.w[:, None]) * u**2 * (1 - u) ** 2
    return np.stack(
        (c * shift, c * (bt - grid.pt), c * (mv(r, grid.etaw) - grid.pw) + dc * shift), axis=-1
    )
