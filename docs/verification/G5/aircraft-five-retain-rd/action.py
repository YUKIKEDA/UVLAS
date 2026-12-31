"""Apply all scalar-to-vector lifts and their transposes to synthetic probe fields."""

import json
import sys
from pathlib import Path

import mesh
import numpy as np
from assemble import spaces
from load import Loads
from scipy.linalg import block_diag
from tensor import slots


def trial(strip, common, whole, dest, order):
    with np.load(whole / f"projection{order}.npz") as f:
        keep, cut = f["keep"], f["cut"]
    fixed = mesh.SKIN[1:5, :7, 0].ravel()
    free = np.setdiff1d(mesh.SKIN[mesh.SKIN >= 0], np.r_[mesh.MISSING, fixed])
    assert len(free) == 12500 and len(fixed) == 28
    members = json.loads(Path("../aircraft-five-rd/ribs.json").read_text())["members"]
    maps = [slots(n) for n in members]
    counts = np.concatenate([np.bincount(ids.ravel()) for ids in maps])
    assert counts.min() == 1
    gram = 0.0
    x = np.sin(np.arange(1, 98938)).reshape((-1, 3))
    g = np.zeros_like(x)
    loads = Loads()
    pos = 0

    def take(n):
        nonlocal pos
        pos += n
        return x[pos - n : pos], g[pos - n : pos]

    direct, dc = take(32)
    dc[:] = loads.force(direct)
    other, do = take(len(free))
    active, da = take(keep.shape[1])
    first = np.load(dest / f"first{order}.npy")
    parent = block_diag(np.column_stack(spaces(common, "coupled", 0, order)), np.eye(28))
    correction = first - parent @ keep
    change = correction @ active
    local = keep @ active
    dl = np.zeros_like(local)
    packed = np.zeros((12576, 3))
    packed[free] = other
    packed[fixed] = local[1210:] + change[1595:]
    ids = mesh.SKIN[mesh.SKIN >= 0]
    force = np.zeros_like(packed)
    force[ids] = loads.force(packed[ids])
    do[:] = force[free]
    dl[1210:] = force[fixed]
    delta = correction[1595:].T @ force[fixed]
    for ids in maps:
        u, d = take(int(ids.max()) + 1)
        np.add.at(d, ids, loads.force(u[ids]))
    storage = {
        "node_map": mesh.SKIN.nbytes + mesh.MISSING.nbytes + fixed.nbytes + free.nbytes,
        "members": sum(m.nbytes for m in maps),
        "projection": keep.nbytes,
        "difference": correction.nbytes,
    }
    for base, n, h, k in [("coupled", 16, 456, 754), ("tail", 7, 642, 468)]:
        if base == "coupled":
            bound, db = local[456:1210], dl[456:1210]
        else:
            bound, db = take(k)
        volume = transform = 0
        for i in range(n):
            core, shared = spaces(common, base, i, order)
            transform += core.nbytes + shared.nbytes
            if base == "coupled" and i == 0:
                u, d = local[:456], dl[:456]
            else:
                u, d = take(h)
            values = core @ u + shared @ bound
            if base == "coupled" and i == 0:
                values += change[:1595]
            r = np.zeros_like(values)
            at = 0
            for p in range(5):
                with np.load(strip / f"{base}-{5 * i + p}.npz") as data:
                    q, keys = data["q"], data["keys"]
                gram = max(gram, np.linalg.norm(q.T @ q - np.eye(q.shape[1])))
                volume += q.nbytes + keys.nbytes
                block = slice(at, at + q.shape[1])
                r[block] = q.T @ loads.force(q @ values[block])
                at += q.shape[1]
            assert at == 1595
            if base == "coupled" and i == 0:
                delta += correction[:1595].T @ r
            d[:] = core.T @ r
            db += shared.T @ r
        storage[f"{base}_volume"] = volume
        storage[f"{base}_basis"] = transform
    assert pos == len(x) and np.all(np.isfinite(g))
    da[:] = keep.T @ dl + delta
    dl += keep @ delta
    projected = np.sum(x * g)
    error = abs(projected - loads.work) / max(np.sum(abs(x * g)), loads.scale)
    prescribed = np.cos(np.arange(1, 208)).reshape((69, 3))
    reaction = cut @ prescribed
    load = -reaction
    recovered = -cut.T @ load
    static = np.max(abs(keep.T @ load))
    recovery = np.max(abs(prescribed - recovered))
    equilibrium = np.max(abs(load + cut @ recovered))
    mutation = np.max(abs(load - cut @ recovered))
    assert mutation > 1e-3
    mixed = -cut @ (cut.T @ dl)
    gap = np.max(abs(mixed - (keep @ da - dl)))
    free = np.max(abs(keep.T @ mixed))
    previous = json.loads((whole / "assemble.json").read_text())
    d = np.linalg.norm(correction, ord=2)
    # Leave room for the measured Gram defect of 1.36e-13 and the QR roundoff.
    assert previous["condition"] < 1 + 1e-12
    assert 0 <= d < 1 - 1e-12
    cond = (1 + 1e-12 + d) / (1 - 1e-12 - d)
    upper = cond * np.sqrt(counts.max() * (1 + gram) / (1 - gram))
    return {
        "perturbation": d / (1 - 1e-12),
        "max_copies": int(counts.max()),
        "gram": gram,
        "condition": upper,
        "dofs": x.size,
        "expanded": loads.n,
        "stored": storage,
        "bytes": sum(storage.values()),
        "direct": loads.work,
        "projected": projected,
        "relative": error,
        "reaction": recovery,
        "equilibrium": equilibrium,
        "free_load": static,
        "wrong_sign": mutation,
        "mixed": gap,
        "mixed_free": free,
        "pass": bool(upper <= 1e8 and max(error, gap, free, static, recovery, equilibrium) <= 1e-9),
    }


if __name__ == "__main__":
    orders = [trial(*map(Path, sys.argv[1:]), i) for i in range(2)]
    prev = json.loads((Path(sys.argv[3]) / "assemble.json").read_text())
    upper = max(
        prev["tail"]["angle_bound"],
        prev["main"]["angle_bound"]
        + prev["cut_angle"]
        + sum(row["perturbation"] for row in orders),
    )
    result = {
        "orders": orders,
        "angle": upper,
        "pass": bool(upper <= 1e-6 and all(row["pass"] for row in orders)),
    }
    print(json.dumps(result, indent=2, allow_nan=False))
