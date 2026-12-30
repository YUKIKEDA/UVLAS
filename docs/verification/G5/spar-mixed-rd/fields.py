"""The A5-04 wing section and the proved PG thickness mode with three enrichments."""

from types import SimpleNamespace

import numpy as np
from geometry import E, F, generators, mv, tr
from motion import closed
from numpy.polynomial.legendre import leggauss
from variational import bound, region

IDS = np.arange(306).reshape(17, 18)
Q = 0.0002 * np.sin(np.arange(1, 307))
V = 0.1 * np.sin(np.arange(1, 307))
ACC = 0.2 * np.cos(np.arange(1, 307))
SCALE = np.tile([0.075] * 3 + [1.0] * 3, 2)


def indices(i):
    nodes = IDS[i : i + 2]
    return np.r_[nodes[:, :6].ravel(), nodes[:, 6:].ravel()]


def modes(g, d, side, pull):
    z = g.t * 0
    one = z + 1
    fn = [(z + d * d - d, z, z, z + 1000 * (2 * d - 1)), (z + d, z, z, one * 1000)]
    for k in (1, -1):
        if k == side:
            edge, rate = bound(0.075 * (g.row + g.t), k)
            span = edge - 0.002 * k
            r = (g.w - 0.002 * k) / span
            fn.append((r, -r * rate / span, 1 / span, z))
        else:
            fn.append((z, z, z, z))
    values = []
    for hat, der in ((1 - g.t, -1), (g.t, 1)):
        for (a, b, c, e), scale in zip(fn, (0.001, 0.001, 0.075, 0.075), strict=True):
            grad = np.stack((hat * b + der * a, hat * c, hat * e), axis=-1)
            fields = np.column_stack((hat * a, mv(tr(pull), grad)))
            values.append(scale * E[:, None, :, None] * fields[None, :, None, :])
    return np.concatenate(values, axis=0)


def sections(i, order):
    values = []
    z, dz = leggauss(order[2])
    for side in (-1, 0, 1):
        g = region(i, side, order)
        ref, _ = closed(g, np.zeros(3))
        for layer, angle in enumerate((0, 45, -45, 90, 90, -45, 45, 0)):
            a = np.deg2rad(angle)
            c, s = np.cos(a), np.sin(a)
            axes = g.axes @ np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
            for h, w in zip(z, dz, strict=True):
                d = (layer + (1 + h) / 2) / 8
                jac = np.stack([g.pt + g.nt * d * 0.001, g.pw + g.nw * d * 0.001, g.n], axis=-1)
                vol = g.area * w * 0.0000625 * np.linalg.det(jac)
                pull = np.linalg.solve(jac, axes)
                eta = mv(tr(ref[:, :3, :3]), g.p + 0.001 * d * g.n - ref[:, :3, 3])
                local = tr(ref[:, :3, :3]) @ axes
                values.append((vol, eta, local, pull[:, 0], modes(g, d, side, pull)))
    vol, arm, u, r, skin = [
        np.concatenate(items, axis=int(j == 4)) for j, items in enumerate(zip(*values, strict=True))
    ]
    if np.min(vol) <= 0:
        raise ValueError("volume")
    ids = indices(i)
    state = np.einsum("i,inab->nab", Q[ids[12:]], skin)
    k = generators(np.zeros(3), 1)[i]
    times = np.tile(np.repeat(np.arange(order[0]), order[1]), len(values))
    refshift = arm @ k[:3, :3].T + k[:3, 3]
    return SimpleNamespace(
        vol=vol,
        arm=arm,
        u=u,
        r=r,
        skin=skin,
        state=state,
        k=k,
        times=times,
        fields=u - refshift[:, :, None] * r[:, None, :],
        ids=ids,
        load=1600 * vol[:, None] * F,
    )
