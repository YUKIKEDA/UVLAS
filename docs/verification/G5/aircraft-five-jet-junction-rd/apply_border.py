"""Apply the vertical border and the transpose pair to the two prescribed states."""

import json
import os
from pathlib import Path

import connected
import join
import numpy as np
import reduce_inner
from interior import Z
from junction import LAM, MU, OUT
from measure import rel
from wing_blocks import DATA


def stiffness(g):
    k = np.zeros((3, g.shape[2], 3, g.shape[3]))
    for i in range(2):
        for j in range(g.shape[1]):
            k[i, :, j] += LAM * g[i, j]
            k[j, :, i] += MU * g[i, j]
    for i in range(3):
        k[i, :, i] += MU * (g[0, 0] + g[1, 1])
    return k.transpose(1, 0, 3, 2).reshape(3 * g.shape[2], 3 * g.shape[3])


def arrays(d):
    ids = d["ids"]
    ext = np.r_[(3 * ids[:, None] + np.arange(3)).ravel(), d["beam"]]
    inner = (3 * d["inner"][:, None] + np.arange(3)).ravel()
    bx = d["bx"].reshape(3 * len(ids), -1)
    bb = d["bb"]
    k = stiffness(d["gg"])
    edge = np.block([[(k + k.T) / 2, bx], [bx.T, (bb + bb.T) / 2]])
    coupling = np.vstack([stiffness(d["gi"]), d["bi"].reshape(len(inner), -1).T])
    return ext, inner, edge, coupling


def evaluate(q, rows):
    external = np.zeros((q.size, 2))
    internal = np.zeros(Z.size)
    for row in rows:
        files = sorted(OUT.glob(f"{row}-*.npz"))
        assert files
        for path in files:
            with np.load(path) as data:
                ext, inner, edge, coupling = arrays(data)
            assert len(ext) == len(np.unique(ext))
            local = q[ext]
            external[ext, 0] += edge @ local
            external[ext, 1] += coupling @ Z.ravel()[inner]
            internal[inner] += coupling.T @ local
    return external, internal


def vertical(ribs, u):
    with np.load(DATA) as data:
        skin = join.Skin(data)
    q = np.vstack([skin.nodes, *skin.coeff]).ravel()
    external, internal = evaluate(q, range(17, 44) if ribs else range(17))
    forces = []
    for f in external.T:
        skin.f = f[:37728].reshape(-1, 3)
        skin.vol = f[37728:].reshape(16, 1595, 3)
        forces.append(skin.reduce())
    inner = reduce_inner.action(Z.ravel(), ribs)[0]
    parts = [*forces, internal]
    values = np.r_[forces[0] + forces[1], internal + inner]
    work = np.r_[u @ forces[0], u @ forces[1], Z.ravel() @ internal]
    record = {"transpose": float(abs(work[1] / work[2] - 1))}
    references = []
    src = Path(os.environ["JET_MOMENT"]) if ribs else Path(os.environ["JET_SPAN"]) / "root"
    baseline, _ = reduce_inner.references(ribs)
    for j, n in enumerate((16, 18)):
        with np.load(src / f"mixed{n}-{ribs}.npz") as data:
            known = [*data["external"], data["inner"]]
            expected = np.r_[known[0] + known[1], known[2] + baseline[:, j]]
            record[n] = {
                "load": [rel(a, b) for a, b in zip(parts, known, strict=True)],
                "work": abs(work / data["work"] - 1).tolist(),
                "all": rel(values, expected),
                "omitted": rel(np.r_[forces[0], inner], expected),
            }
            references.append(expected)
    return values, np.column_stack(references), record


def run():
    ks = connected.beams()
    u, rhs = connected.inputs(ks)
    force = connected.action(u, ks)
    a, x, web = vertical(False, u)
    b, y, ribs = vertical(True, u)
    main = (a + b).astype(np.longdouble)
    main[: len(u)] += force
    reference = (x + y).astype(np.longdouble)
    reference[: len(u)] += rhs
    assert main.shape == (84051,)
    z = np.r_[u, Z.ravel()].astype(np.longdouble)
    report = {"web": web, "ribs": ribs}
    for n, ref in zip((16, 18), reference.T, strict=True):
        report[n] = {"load": rel(main, ref), "work": rel(z @ main, z @ ref)}
    np.savez(OUT / "wing.npz", state=z, force=main, rhs=reference)
    print(json.dumps(report, indent=2, allow_nan=False))


if __name__ == "__main__":
    run()
