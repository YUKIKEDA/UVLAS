"""Constrain the first strip, compare volume spaces and count persistent arrays."""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from volume import extract


def spaces(common, base, i, order):
    with np.load(common / base / f"{i}-{order}.npz") as f:
        core = f["core"]
    shared = np.load(common / "sparse" / base / f"orthogonal{order}.npy", mmap_mode="r")
    return core, shared[1595 * i : 1595 * (i + 1)]


def project(source, strip, common, whole, order, *, basis=None):
    core, boundary = spaces(common, "coupled", 0, order)
    local = np.column_stack([core, boundary])
    with np.load(strip / "coupled-3.npz") as f:
        ids = f["keys"] < 3072
        keys = f["keys"][ids]
        vol = f["q"][ids] @ local[945:1270]
    tags = np.r_[keys, 3072:3100]
    ids, values = extract(whole / f"kernel{order}.txt", 768)
    assert np.all(np.isin(ids, tags))
    allowed = np.zeros((len(tags), 22))
    allowed[np.searchsorted(tags, ids)] = values
    q, r = np.linalg.qr(allowed)
    cell = block_diag(vol, np.eye(28))
    rejected = cell - q @ (q.T @ cell)
    test = rejected
    dest = whole
    if basis is not None:
        parent = block_diag(local, np.eye(28))
        test = parent - basis @ (basis.T @ parent)
        dest = whole / "early"
        dest.mkdir(exist_ok=True)
    _, s, v = np.linalg.svd(test, full_matrices=True)
    keep = v[69:].T
    cut = v[:69].T
    assert keep.shape == (1238, 1169)
    np.savez(dest / f"projection{order}.npz", keep=keep, cut=cut)
    removed = np.vstack(
        [spaces(common, "coupled", i, order)[1] @ cut[456:1210] for i in range(16)] + [cut[1210:]]
    )
    removed[:1595] += core @ cut[:456]
    removed = np.linalg.qr(removed)[0]
    prior = json.loads((source / "coupled-sparse.json").read_text())["orders"][order]
    upper = max(prior["core_residual"], *prior["residual"]["orthogonal"].values()) * np.sqrt(
        len(keep)
    )
    return removed, {
        "mode_condition": np.linalg.cond(r),
        "last": s[68],
        "next": s[69],
        "test": np.max(abs(test @ keep)),
        "cell": np.max(abs(rejected @ keep)),
        "other_bound": upper,
        "constraint_condition": np.linalg.cond(keep),
        "bytes": keep.nbytes,
    }


def compare(source, common, base):
    prior = json.loads((source / f"{base}-sparse.json").read_text())
    n = 16 if base == "coupled" else 7
    separate = 0.0
    cross = np.zeros(2)
    gram = np.zeros(2)
    size = 0
    for i in range(n):
        a, x = spaces(common, base, i, 0)
        b, y = spaces(common, base, i, 1)
        separate = max(separate, np.linalg.norm(a - b @ (b.T @ a), ord=2))
        for j, (u, z) in enumerate([(a, x), (b, y)]):
            cross[j] += np.linalg.norm(u.T @ z) ** 2
            gram[j] = max(gram[j], np.linalg.norm(u.T @ u - np.eye(u.shape[1])))
        size += a.nbytes + x.nbytes
    perturb = gram + np.sqrt(cross)
    boundary = prior["angle"]
    # Account also for roundoff inside the orthonormalized shared columns.
    for j in range(2):
        z = np.load(common / "sparse" / base / f"orthogonal{j}.npy", mmap_mode="r")
        perturb[j] += np.linalg.norm(z.T @ z - np.eye(z.shape[1]))
    condition = np.sqrt((1 + perturb.max()) / (1 - perturb.max()))
    return {
        "core_angle": separate,
        "shared_angle": boundary,
        "projection_error": max(perturb),
        "angle_bound": separate + boundary + sum(perturb),
        "condition": condition,
        "bytes": size,
    }


def run(strip, common, whole, bases=(None, None)):
    source = Path("../aircraft-five-common-rd")
    (a, p), (b, q) = [project(source, strip, common, whole, i, basis=bases[i]) for i in range(2)]
    delta = np.linalg.norm(a - b @ (b.T @ a), ord=2)
    main = compare(source, common, "coupled")
    tail = compare(source, common, "tail")
    upper = max(main["angle_bound"] + delta, tail["angle_bound"])
    residual = max(max(r["cell"], r["other_bound"]) for r in (p, q))
    condition = max(
        tail["condition"],
        main["condition"] * max(p["constraint_condition"], q["constraint_condition"]),
    )
    return {
        "main": main,
        "tail": tail,
        "fixed": [p, q],
        "cut_angle": delta,
        "upper": upper,
        "condition": condition,
        "residual": residual,
        "pass": bool(upper <= 1e-6 and condition <= 1e8 and residual <= 1e-9),
    }


if __name__ == "__main__":
    sys.set_int_max_str_digits(100000)
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=2, allow_nan=False))
