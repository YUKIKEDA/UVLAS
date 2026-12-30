"""Supported wing power from acceleration versus finite changes of kinetic energy."""

import json
import sys
from types import SimpleNamespace
from unittest.mock import patch

import action
import cells
import direct
import mass
import mesh
import numpy as np
import pullback
from geometry import HALF, F, K, generators, mv, tr
from mechanics import LAW
from motion import closed
from points import STEPS, extrapolate, integrate


def mode(g, p):
    row = g.row[0]
    y = 0.075 * (row + g.t)
    c = 0.4 - y / 6
    scale = 4 / (0.4 - row * 0.075 / 6)
    s = (g.p[:, 0] + HALF * g.n[:, 0] - K * y - p * c / 4) * scale
    st = (g.pt[:, 0] + HALF * g.nt[:, 0] - 0.075 * K + 0.075 * p / 24) * scale
    sw = (g.pw[:, 0] + HALF * g.nw[:, 0]) * scale
    b = 1 - g.t / (32 - row)
    if p == 1:
        active = s > 0.5
        f = (s - 0.5) * (b - s)
        fs = b + 0.5 - 2 * s
        ft = -(s - 0.5) / (32 - row)
    else:
        active = s < 0.5
        f = s * (0.5 - s)
        fs = 0.5 - 2 * s
        ft = 0
    if np.any(active & (abs(g.w) <= 0.002)):
        raise ValueError("PG mode on the bond")
    h = 32 * np.minimum(g.t, 1 - g.t) * active
    dh = 32 * np.sign(0.5 - g.t) * active
    a = f * h
    vt = dh * f + h * (fs * st + ft)
    vw = fs * h * sw
    nz = g.n[:, 2]
    values = np.column_stack([a * nz, vt * nz + a * g.nt[:, 2], vw * nz + a * g.nw[:, 2]])
    return (values[:, :, None] * [-0.5, 1, 0]).reshape(len(s), 9) * 0.001


def directions():
    q, _ = mesh.directions()
    q = q.reshape(-1, 3, 4)
    paths = np.stack([q[:, :, 3], q[:, :, :3].sum(axis=2), q[:, :, 3] / 0.0002], axis=-1)
    paths[:32, :, 2] = np.sin(np.arange(1, 97)).reshape(32, 3)
    j = np.arange(37729, 37921).reshape(-1, 3)
    extra = np.stack([0 * j, np.cos(j), np.sin(j)], axis=-1)
    return np.concatenate([paths, extra])


def finite(chain, row, t, q):
    values = {}
    u = np.zeros((17, 6, 2))
    u[1:] = q[:32, :, 1:].reshape(16, 6, 2)
    u[:, :3] *= 0.075
    for k in range(-8, 9):
        v = u[row : row + 2] @ [1, k * 0.00025]
        with patch.object(direct, "DIRECTIONS", v[None]):
            values[k] = tuple(a[0, row] for a in direct.samples(chain, t, k * 0.0005))
    return values


def analytic(g, m, jet, beam, skin):
    x, dx, d2 = pullback.linearize(g, jet)
    motion = np.einsum("knij,km->mnij", dx[-len(beam) :], beam) + skin
    x += motion[0]
    v = motion[1]
    a = motion[2]
    bias = action.acceleration(d2, beam[:, 1])
    f = x[:, None] @ m.grad
    df = v[:, None] @ m.grad
    eps = pullback.voigt(tr(f) @ f - np.eye(3)) / 2
    de = pullback.voigt(tr(f) @ df)
    elastic = np.sum((eps @ LAW) * de * m.vol[..., None])
    vel = v[:, :, :3] @ m.basis.T
    acc = a[:, :, :3] @ m.basis.T
    conv = bias[:, :, :3] @ m.basis.T
    dm = 1600 * m.vol
    no_bias = np.sum(np.sum(vel * acc, axis=1) * dm)
    corr = np.sum(np.sum(vel * conv, axis=1) * dm)
    power = np.sum((F @ vel) * dm)
    return np.array([no_bias + corr, elastic, power]), no_bias, float(np.linalg.det(f).min())


def evaluate(g, m, poses, skin):
    i = g.row[0]
    base, _ = closed(g, np.zeros(3))
    r = tr(base[:, :3, :3])
    arm = mv(
        r[:, None], g.p[:, None] + g.n[:, None] * (m.d * 0.001)[:, None] - base[:, None, :3, 3]
    )
    gen = generators(np.zeros(3), 1)[i]
    change = arm @ gen[:3, :3].T + gen[:3, 3]
    rate = m.pull[:, :, 0, :]
    axes = r[:, None] @ m.frame - change[..., None] * rate[:, :, None]
    material = SimpleNamespace(vol=m.vol.ravel())
    positions = {}
    energies = {}
    for k, (v, w, p, rot) in poses.items():
        step = k * 0.0005
        delta = skin[0] + step * (skin[1] + step * skin[2] / 2)
        u = rot[g.station, None]
        loc = p[g.station, None] + mv(u, arm) + m.basis @ tr(delta[:, :, :3])
        positions[k] = loc
        if k in STEPS:
            tangent = v + np.cross(w, arm)
            image = u @ (axes + tangent[..., None] * rate[:, :, None]) + delta[:, None] @ m.grad
            strain = integrate(material, image.reshape(1, -1, 3, 3))[0]
            work = np.sum((loc @ F) * m.vol) * 1600
            energies[k] = [strain, work]
    result = {}
    for k in STEPS:
        vel, _ = extrapolate({j: positions[k + j] for j in STEPS})
        kin = 800 * np.sum(np.sum(vel**2, axis=-1) * m.vol)
        result[k] = np.array([kin, *energies[k]])
    return extrapolate(result)[0]


def run(n=16):
    q = directions()
    chain = mass.frames(1)
    left, log = pullback.element.interpolate(chain)
    target = np.zeros(3)
    direct_values = np.zeros(3)
    omitted = 0.0
    minimum = np.inf
    for row in range(n):
        times = cells.timeline(row)
        poses = finite(chain, row, times, q)
        pose = pullback.element.pose(left, log, times)
        jet = pose, pullback.product(pose, log[:, :, :, None])
        for p in range(4):
            for _, _, g in cells.regions(row, p, times):
                m = pullback.material(g)
                beam = mesh.blocks(*g.sector)
                ids, field = cells.auxiliary(g, embed_pg=True)
                aux = np.einsum("nrs,sij->jnir", field, q[ids])
                aux += q[12576 + 4 * row + p].T[:, None, :, None] * mode(g, p)[None, :, None, :]
                value, missing, det = analytic(g, m, jet, q[beam[beam < 32]].reshape(-1, 3), aux)
                target += value
                omitted += missing
                minimum = min(minimum, det)
                direct_values += evaluate(g, m, poses, aux)
        print(row, target, direct_values, file=sys.stderr, flush=True)
    scale = 1e-9 + 1e-5 * abs(direct_values)
    ratio = abs(target - direct_values) / scale
    negative = abs(omitted - direct_values[0]) / scale[0]
    return {
        "rows": n,
        "actual": target.tolist(),
        "reference": direct_values.tolist(),
        "min_det": minimum,
        "ratio": ratio.tolist(),
        "omitted": negative,
        "verified": bool(minimum > 0 and max(ratio) <= 1),
        "detected": bool(negative > 1),
    }


if __name__ == "__main__":
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False))
    raise SystemExit(not (result["verified"] and result["detected"]))
