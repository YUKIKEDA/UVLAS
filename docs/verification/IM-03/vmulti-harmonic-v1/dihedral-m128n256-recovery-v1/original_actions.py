"""Enclose unpaired primal and transpose products and all 16 wing observables."""
import argparse
from hashlib import sha256
import fcntl
import json
import os
from pathlib import Path

from flint import acb, arb
import numpy as np

import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bounds
import dual_phase
import high_endpoint
import inverse_defect
import positive_observations as observe
import recover
import signed_tail
import tail_dihedral

CHUNK = 128
INNER = 8192


class Original:
    def __init__(self, source, m, n):
        self.source = source
        self.size = 2*m*n
        self.cols = np.arange(self.size)
        self.perm = self.cols.reshape(-1, n)[:, ::-1].ravel()
        self.left = self.cols[self.cols % n < n//2]
        self.position = np.empty(self.size, dtype=np.int64)
        self.position[self.left] = self.position[self.perm[self.left]] = np.arange(len(self.left))

    def tile(self, rows, cols):
        raw_rows = self.position[rows]
        lo, hi = int(raw_rows.min()), int(raw_rows.max())+1
        if isinstance(self.source, Path):
            block = np.memmap(self.source, mode="r", dtype="<c16", shape=(hi-lo, self.size),
                              offset=len(recover.npy_header()) + lo*self.size*16)
        else:
            block = self.source[lo:hi]
        out = np.empty((len(rows), len(cols)), dtype="<c16")
        direct = rows == self.left[raw_rows]
        for mask, indices in ((direct, cols), (~direct, self.perm[cols])):
            if mask.any():
                out[mask] = block[np.ix_(raw_rows[mask]-lo, indices)]
        return out


def products(matrix, rows, vectors, transpose, inner=INNER):
    result = [[acb(0) for _ in range(4)] for _ in rows]
    for start in range(0, matrix.size, inner):
        indices = matrix.cols[start:start+inner]
        block = matrix.tile(indices, rows).T.copy() if transpose else matrix.tile(rows, indices)
        for j in range(4):
            vector = vectors[indices, j]
            rr = dual_phase.outward_real_dot(block.real, vector.real)
            ii = dual_phase.outward_real_dot(block.imag, vector.imag)
            ri = dual_phase.outward_real_dot(block.real, vector.imag)
            ir = dual_phase.outward_real_dot(block.imag, vector.real)
            for line, a, b, c, d in zip(result, rr, ii, ri, ir, strict=True):
                line[j] += acb(a-b, c+d)
    return result


def record(folder, parent, stage, begin, rows, make):
    path = folder / f"{stage}-{begin:05}.json"
    if not path.exists():
        values = make()
        data = dict(parent=parent, stage=stage, begin=begin, values=values)
        recover.publish(path, dict(data=data, digest=inverse_defect.fingerprint(data)))
    raw = bounds.read(path)
    data = raw["data"]
    if (inverse_defect.fingerprint(data) != raw["digest"] or data["stage"] != stage
            or data["parent"] != parent or data["begin"] != begin
            or len(data["values"]) != len(rows)):
        raise ValueError("Invalid original action record")
    return data["values"]


def expanded(matrix, x, z):
    if x.shape != (len(matrix.left), 4) or z.shape != x.shape:
        raise ValueError("Incomplete drive or dual coverage")
    if not np.isfinite(x).all() or not np.isfinite(z).all() or not np.array_equal(z/2*2, z):
        raise ValueError("Invalid original solution words")
    return x[matrix.position], z[matrix.position]/2


def residuals(matrix, x, z, rhs, loads, folder, owner, chunk=CHUNK, inner=INNER):
    r = [[] for _ in range(4)]
    d = [[] for _ in range(4)]
    for start in range(0, matrix.size, chunk):
        rows = matrix.cols[start:start+chunk]

        def compute():
            p = products(matrix, rows, x, False, inner)
            a = products(matrix, rows, z, True, inner)
            return [dict(row=int(i), primal=[observe.rz(rhs[int(i), j]-pi[j]) for j in range(4)],
                         dual=[observe.rz(loads[j, int(i)]-ai[j]) for j in range(4)])
                    for i, pi, ai in zip(rows, p, a, strict=True)]

        results = record(folder, owner, "original", start, rows, compute)
        for i, item in zip(rows, results, strict=True):
            if item["row"] != i:
                raise ValueError("Wrong original row")
            for name, values in (("primal", r), ("dual", d)):
                for output, value in zip(values, item[name], strict=True):
                    ball = bounds.complex_ball(value)
                    if not ball.is_finite():
                        raise ValueError("Unresolved original action")
                    output.append(ball)
    return r, d


def certify(data, matrix, x, z, k, delta, out, parent, chunk=CHUNK, inner=INNER):
    _, points, normals, topo, rhs, loads, *_ = data
    x, z = expanded(matrix, x, z)
    identity = dict(parent=parent, kernel=recover.digest(Path(__file__)),
                    inputs=sha256(x.tobytes()+z.tobytes()).hexdigest(),
                    k=str(k), delta=str(delta), rows=matrix.size, chunk=chunk, inner=inner)
    recover.publish(out / "ticket.json", identity)
    owner = recover.digest(out / "ticket.json")
    r, d = residuals(matrix, x, z, rhs, loads, out, owner, chunk, inner)
    xx, zz = phase.ball_matrix(x), phase.ball_matrix(z)
    gamma = [observe.bounds(xx[i, j] for i in range(matrix.size)) for j in range(4)]
    dual = [[zz[i, j] for i in range(matrix.size)] for j in range(4)]
    nr, nd, nz = ([fn(v) for v in vals] for fn, vals in
                  [(observe.bounds, r), (observe.l1, d), (observe.l1, dual)])
    nominal = loads * xx
    records = []
    for i in range(4):
        for j in range(4):
            correction = sum(a*b for a, b in zip(dual[i], r[j], strict=True))
            center = nominal[i, j]+correction
            records.append(dict(wing_quantity=observe.LABELS[i], drive=observe.DRIVES[j],
                                corrected_frozen=observe.rz(center), gamma_inf=str(gamma[j]),
                                primal_residual_inf=str(nr[j]), dual_residual_l1=str(nd[i]),
                                dual_l1=str(nz[i])))
    # Reflection preserves the complete endpoint action. Its certified radius
    # is also shared, with the same two original row owners.
    edges = [(a, b, tail_dihedral.distance(a, b).upper()) for _, a, b in topo.release]
    g = [[xx[i, j] for i, _, _ in topo.release] for j in range(4)]
    signed_tail.STATE = points, normals, edges, g, [[abs(v).upper() for v in col] for col in g]
    tail = []
    for start in range(0, len(matrix.left), chunk):
        ids = matrix.left[start:start+chunk]
        block = record(out, owner, "tail", start, ids,
                       lambda: [high_endpoint.row_receipt(int(i)) for i in ids])
        if [v[0] for v in block] != ids.tolist():
            raise ValueError("Unknown trailing edge owner")
        tail.extend(block)
    original = [tail[p] for p in matrix.position]
    terms = [[bounds.complex_ball(v[1][j]) for v in original] for j in range(4)]
    extra = [[bounds.upper(v[2][j]) for v in original] for j in range(4)]
    widths = [bounds.upper(v[3]) for v in original]
    ki, limit, values = signed_tail.apply(terms, extra, widths, records, k, delta, gamma, dual)
    if len(values) != 16:
        raise ValueError("Missing load or drive")
    summary = dict(owner=owner, rows=matrix.size, drives=4, duals=4,
                   finite_primal_inf=[str((a+delta*b).upper()) for a, b in zip(nr, gamma, strict=True)],
                   finite_dual_l1=[str((a+delta*b).upper()) for a, b in zip(nd, nz, strict=True)],
                   infinite_inverse_upper=str(ki), tail_operator_upper=str(limit),
                   records=records, observations=values)
    recover.publish(out / "observations.json", summary)
    return summary, r, d


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "matrix", "proof", "even", "defect", "out"):
        p.add_argument(name, type=Path)
    args = p.parse_args()
    repo, matrix, proof, even, defect, out = (v.resolve() for v in
        (args.repo, args.matrix, args.proof, args.even, args.defect, args.out))
    if any(out.is_relative_to(v) or v.is_relative_to(out) for v in (repo, matrix, proof, even, defect)):
        p.error("Use a separate observation directory")
    if not (defect/"summary.json").is_file() or not (even/"columns-complete.json").is_file():
        raise ValueError("Completed defect and solution required")
    out.mkdir(parents=True, exist_ok=True)
    lock = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        lu = inverse_defect.formal_lu.formal(repo, matrix, proof, even, 0, 0)
        if lu["phase"] != "columns-complete":
            raise ValueError("Missing inverse stage")
        age = bounds.upper(bounds.read(proof/"summary.json")["l1_upper"])
        path = matrix / "q-half-48.npy"
        def columns(i, j):
            return inverse_defect.formal_lu.panel(path, recover.ROWS, i, j)
        source = dict(matrix=recover.EXPECTED, proof=recover.digest(proof/"summary.json"))
        result = inverse_defect.compute(columns, even, defect, recover.ROWS, source, age, 0)
        if not result["complete"]:
            raise ValueError("Missing inverse defect groups")
        k = bounds.upper(result["stored"]["inverse_norm_upper"])
        delta = (age+bounds.upper(result["fold_upper"])).upper()
        x, z = (np.load(even/f"{name}.npy", allow_pickle=False) for name in ("primal", "dual"))
        data = geometry.geometry(repo, recover.M, recover.N)
        original = Original(path, recover.M, recover.N)
        receipt, _, _ = certify(data, original, x, z, k, delta, out,
                                 recover.digest(defect/"summary.json"))
        print(json.dumps(receipt, indent=2))
    finally:
        os.close(lock)


if __name__ == "__main__":
    main()
