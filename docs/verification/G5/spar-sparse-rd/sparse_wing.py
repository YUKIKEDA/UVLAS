"""Full nodal block assembly and projected work comparisons."""

import json
import sys
from pathlib import Path
from time import perf_counter

import mass
import mesh
import numpy as np
import probe
import pullback
from scipy.sparse import bsr_matrix


def compare(x, y):
    errors = {}
    negative = {}
    for name, value in x.items():
        floor = np.full_like(value, 1e-9)
        if name == "load_tangent":
            floor[:] = 1e-7
            floor[0, 0] = 1e-9
        scale = floor + 1e-5 * np.abs(y[name])
        errors[name] = np.abs(value - y[name]) / scale
        if name in ("mass", "tangent"):
            negative[name] = (np.abs(y[name]) / scale)[np.triu_indices(3, 1)]
    return errors, negative


def run():
    start = perf_counter()
    keys, index, ptr = mesh.structure()
    count = 9 * int(np.sum((keys // 12576 >= 32) & (index >= 32)))
    upper = json.loads(Path("../spar-inplane-rd/storage.json").read_text())["auxiliary_pairs_upper"]
    shape = (37728, 37728)
    values = np.zeros((2, len(keys), 3, 3))
    forces = np.zeros((shape[0], 2))
    ext = np.zeros((96, 96))
    q, nnz = mesh.directions()
    chain = mass.frames(1)
    jet = pullback.series(chain)
    done = perf_counter()
    poses = probe.paths(chain, q)
    energy = work = weight = 0.0
    det = np.inf
    analytic = direct = 0.0
    expected = {}
    for row, col in mesh.PATCHES:
        tic = perf_counter()
        g = mesh.grid(row, col)
        m = pullback.material(g)
        ids = g.ids
        dofs = (3 * ids[:, None] + np.arange(3)).ravel()
        u = q[dofs]
        out = pullback.assemble(g, m, jet, u)
        keys_local = ids[:, None] * 12576 + ids
        loc = np.searchsorted(keys, keys_local)
        if not np.array_equal(keys[loc], keys_local):
            raise ValueError("invalid pattern")
        for j, local in enumerate((out.mass, out.k)):
            values[j, loc] += local.reshape(len(ids), 3, len(ids), 3).transpose(0, 2, 1, 3)
        beam = dofs[dofs < 96]
        ext[np.ix_(beam, beam)] += out.ext
        forces[dofs] += out.forces
        weight += out.weight
        energy += out.energy
        work += out.work
        det = min(det, out.det)
        before = perf_counter()
        analytic += before - tic
        for k, v in probe.sample(g, m, u, poses).items():
            expected[k] = expected.get(k, 0) + v
        direct += perf_counter() - before
        if col == 5 and row % 4 == 3:
            print(row, analytic, direct, file=sys.stderr, flush=True)
    tic = perf_counter()
    x = q[:, :3]
    internal, external = (x.T @ forces).T
    actual = {
        "work": work,
        "energy": energy,
        "internal": internal,
        "external": external,
        "load_tangent": x[:96].T @ ext @ x[:96],
    }
    for name, data in zip(("mass", "tangent"), values, strict=True):
        matrix = bsr_matrix((data, index, ptr), shape=shape, copy=False)
        actual[name] = x.T @ (matrix @ x)
    product = perf_counter() - tic
    errors, negative = compare(actual, expected)
    delta = abs(weight / mass.REFERENCE - 1)
    np.linalg.cholesky(actual["mass"])
    passed = (
        count <= upper
        and delta <= 1e-8
        and det > 0
        and all(np.max(v) <= 1 for v in errors.values())
    )
    detected = all(np.min(v) > 1 for v in negative.values())
    return {
        "elements": len(mesh.PATCHES),
        "area_points": len(mesh.PATCHES) * mesh.ORDER**2,
        "total_blocks": len(keys),
        "auxiliary_entries": count,
        "pg_map_nnz": nnz,
        "values_bytes": values.nbytes,
        "pattern_bytes": index.nbytes + ptr.nbytes,
        "seconds": {
            "setup": done - start,
            "assembly": analytic,
            "project": product,
            "comparison": direct,
        },
        "weight_kg": weight,
        "relative_mass": delta,
        "min_det": det,
        "projected": actual,
        "reference": expected,
        "ratios": errors,
        "omitted": negative,
        "verified": bool(passed),
        "detected": bool(detected),
    }


if __name__ == "__main__":
    result = run()
    print(json.dumps(result, indent=2, allow_nan=False, default=lambda a: a.tolist()))
    raise SystemExit(not (result["verified"] and result["detected"]))
