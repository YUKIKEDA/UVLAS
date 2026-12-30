"""Three-dimensional layer moments, inertia, stress and virtual work."""

import numpy as np
from geometry import ROT, SHIFT, A, D, E, F, mv, tr
from motion import reference, response

E1, E2 = 135e9, 10e9
NORMAL = np.linalg.inv(
    np.array(
        [
            [1 / E1, -0.3 / E1, -0.3 / E1],
            [-0.3 / E1, 1 / E2, -0.35 / E2],
            [-0.3 / E1, -0.35 / E2, 1 / E2],
        ]
    )
)
LAW = np.zeros((6, 6))
LAW[:3, :3] = NORMAL
LAW[3:, 3:] = np.diag([3.8e9, 5e9, 5e9])
FREE = np.outer(E[2], E[2]) * 0.001


def integrate(g):
    g.layers = []
    g.moments = np.zeros((3, len(g.t)))
    for depth, weight, axes in g.depth:
        J = np.stack([g.pt + g.nt * depth, g.pw + g.nw * depth, g.n], axis=-1)
        volume = g.area * weight * np.linalg.det(J)
        if np.min(volume) <= 0:
            raise ValueError("reference orientation")
        g.layers.append((volume, np.linalg.inv(J), axes))
        for j in range(3):
            g.moments[j] += volume * 1600 * depth**j
    return g


def engineering(strain):
    return np.column_stack(
        (
            np.diagonal(strain, axis1=1, axis2=2),
            strain[:, 1, 2] + strain[:, 2, 1],
            strain[:, 0, 2] + strain[:, 2, 0],
            strain[:, 0, 1] + strain[:, 1, 0],
        )
    )


def gradient(x, alpha):
    return np.stack(
        [x[:, :, 1], x[:, :, 2], np.broadcast_to(0.001 * alpha * E[2], x[:, :, 0].shape)], axis=-1
    )


def dot(u, v):
    return np.einsum("ni,ni->n", u, v)


def inertia(g, v, bias, modes):
    m0, m1, m2 = g.moments
    mass = np.einsum("n,nki,nkj->ij", m0, modes, modes)
    cross = np.einsum("n,nki,kj->ij", m1, modes, FREE)
    mass += cross + cross.T + m2.sum() * (FREE.T @ FREE)
    w = FREE @ D
    a = mv(modes, A) + bias
    z = FREE @ A
    power = m0 @ dot(v, a) + m1 @ (v @ z + a @ w) + m2.sum() * (w @ z)
    return {
        "mass": mass,
        "total": m0.sum(),
        "kinetic": D @ mass @ D / 2,
        "inertia": power,
        "work": g.contact @ (v @ F),
    }


def analytic(g, q):
    x, v, bias, modes = response(g, q)
    values = inertia(g, v[:, :, 0], bias[:, :, 0], modes)
    dx = gradient(x, q[2])
    dv = gradient(v, D[2])
    da = gradient(bias, 0)
    energy = first = second = geometric = wrong = 0.0
    det = 1.0
    for vol, inv, axes in g.layers:
        f = E + dx @ inv
        det = min(det, np.min(np.linalg.det(f)))
        c = tr(f) @ f
        wrongstrain = engineering(tr(g.axes) @ ((c - E) / 2) @ g.axes)
        wrong += vol @ dot(wrongstrain, wrongstrain @ LAW) / 2
        u = f @ axes
        du = dv @ inv @ axes
        ddu = da @ inv @ axes
        eps = engineering(tr(axes) @ ((c - E) / 2) @ axes)
        de = engineering((tr(du) @ u + tr(u) @ du) / 2)
        dde = engineering(tr(du) @ du)
        geom = engineering((tr(ddu) @ u + tr(u) @ ddu) / 2)
        stress = eps @ LAW
        energy += vol @ dot(eps, stress) / 2
        first += vol @ dot(de, stress)
        second += vol @ (dot(dde, stress) + dot(de, de @ LAW))
        geometric += vol @ dot(geom, stress)
    values.update(energy=energy, gradient=first, tangent=second + geometric)
    turned = ROT @ F
    kin = 0.0
    for (depth, _, _), (vol, _, _) in zip(g.depth, g.layers, strict=True):
        velocity = (v[:, :, 0] + depth * (FREE @ D)) @ ROT.T
        kin += 800 * vol @ dot(velocity, velocity)
    rigid = max(
        abs(kin - values["kinetic"]),
        abs(g.contact @ ((v[:, :, 0] @ ROT.T) @ turned) - values["work"]),
        np.max(
            abs((g.p @ ROT.T + SHIFT + x[:, :, 0] @ ROT.T) - ((g.p + x[:, :, 0]) @ ROT.T + SHIFT))
        ),
    )
    return (
        values,
        {
            "det": det,
            "rigid": rigid,
            "minimum": np.linalg.eigvalsh(values["mass"])[0],
            "symmetry": np.max(abs(values["mass"] - values["mass"].T)),
        },
        {
            "energy": wrong,
            "kinetic": g.moments[2].sum() * (0.001 * D[2]) ** 2 / 2,
            "tangent": second,
        },
    )


def potential(g, q):
    x = reference(g, q)
    work = g.contact @ (x[:, :, 0] @ F)
    energy = 0.0
    for vol, inv, axes in g.layers:
        deriv = inv @ axes
        images = (
            axes + x[:, :, 1:3] @ deriv[:, :2, :] + 0.001 * q[2] * E[2, :, None] * deriv[:, 2:3, :]
        )
        a, b, c = tr(images).transpose(1, 0, 2)
        normal = (np.column_stack([dot(a, a), dot(b, b), dot(c, c)]) - 1) / 2
        shear = 3.8e9 * dot(b, c) ** 2 + 5e9 * (dot(a, b) ** 2 + dot(a, c) ** 2)
        energy += vol @ (dot(normal, normal @ NORMAL) + shear) / 2
    return np.array([energy, work])


def diff(rows, h):
    a, b, c, d, e = rows
    return (8 * (d - b) - (e - a)) / (12 * h), (16 * ((d - c) + (b - c)) - ((e - c) + (a - c))) / (
        12 * h * h
    )


def independent(g, q, h):
    steps = h * np.arange(-2, 3)
    values = [potential(g, q + s * D) for s in steps]
    first, second = diff(values, h)

    def at(state):
        return reference(g, state)[:, :, 0]

    modes = np.stack([diff([at(q + s * d) for s in steps], h)[0] for d in E], axis=-1)
    v, a = diff([at(q + s * D + s * s * A / 2) for s in steps], h)
    kinetic = power = total = 0.0
    mass = np.zeros((3, 3))
    for (depth, _, _), (vol, _, _) in zip(g.depth, g.layers, strict=True):
        total += 1600 * vol.sum()
        j = modes + depth * FREE
        velocity = v + depth * (FREE @ D)
        accel = a + depth * (FREE @ A)
        kinetic += 800 * vol @ dot(velocity, velocity)
        power += 1600 * vol @ dot(velocity, accel)
        mass += 1600 * np.einsum("n,nij->ij", vol, tr(j) @ j)
    return {
        "energy": values[2][0],
        "gradient": first[0],
        "tangent": second[0],
        "work": first[1],
        "mass": mass,
        "total": total,
        "kinetic": kinetic,
        "inertia": power,
    }
