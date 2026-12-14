"""Continuous-age enclosure for restored M128/N256 original rows."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import arb
import numpy as np

import certify_dihedral as proof
import recover


def split_box(q, group, failure):
    first, strips, kind, _ = group
    cause = failure.__cause__
    if (kind != "box" or not isinstance(cause, ValueError)
            or not str(cause).startswith("Uncertified near age subdivision: ")):
        raise failure
    return [(first + offset, [strip], "individual",
             lambda t, a=strip[1], b=strip[2]: proof.individual(q, a, b, t))
            for offset, strip in enumerate(strips)]


def evaluate(row, points, strips, static, saved, remaining, check=True):
    """Only replace a box that exhausted the frozen depth-26 scheduler."""
    groups = proof.spans(points[row], strips)
    previous = proof.age.spans_for
    replacements = []
    try:
        proof.age.spans_for = lambda q, s: groups
        while True:
            try:
                result = original_evaluate(row, points, strips, static, saved, remaining, check)
                break
            except ValueError as exc:
                for index, group in enumerate(groups):
                    first, subset, kind, _ = group
                    if str(exc) == f"row={row} first={first} count={len(subset)} class={kind}":
                        split = split_box(points[row], group, exc)
                        depths = [max(p[3] for p in proof.age.schedule(bound)[0])
                                  for _, _, _, bound in split]
                        groups[index:index+1] = split
                        replacements.append(dict(first=first, depths=depths))
                        break
                else:
                    raise
                if [c for _, s, _, _ in groups for c, _, _ in s] != [c for c, _, _ in strips]:
                    raise ValueError("Lost, duplicated or reordered release column")
        diagnostics[int(row)] = replacements
        return result
    finally:
        proof.age.spans_for = previous


original_evaluate = proof.age.evaluate
diagnostics = {}


def prepare(repo, raw):
    m, n = recover.M, recover.N
    proof.CORE = arb(0)
    ref, q, normal, topo, _, _, q64, n64, panels, mirror = proof.geometry(repo, m, n)
    _, closed, _, _ = proof.phase.geometry(m, n)
    control = [tuple(proof.three.shifted(v, i < m*n) for v in f) for i, f in enumerate(closed)]
    proof.NORMALS = {id(x): nj for x, nj in zip(q, normal, strict=True)}
    proof.age.TARGET = arb("3e-8")
    proof.age.enclose_finite = proof.finite
    proof.age.evaluate = evaluate
    proof.phase.age_coefficient = proof.reference
    proof.STATE = m, n, q, normal, topo, q64, n64, panels, mirror, ref, raw, control


def row_bounds(row):
    if row["near_individual_columns"] + row["near_box_columns"] != 2 * recover.N:
        raise ValueError("Incomplete age columns")
    if row["mirror"] != recover.MIRROR[row["row"]]:
        raise ValueError("Unexpected reflected receiver")
    result = []
    for s, d in zip(row["static"], row["dynamic_plus_addition_l1_upper"], strict=True):
        if not (arb(s).lower() >= 0 and arb(d).upper() >= arb(row["total_analytic_l1_upper"]).lower() >= 0):
            raise ValueError("Invalid enclosure or missing analytic remainder")
        bound = (arb(s).upper() + arb(d).upper()).upper()
        if not bound < proof.CAP:
            raise ValueError("Continuous row error exceeded 1e-5")
        result.append(str(bound))
    if len(result) != 2:
        raise ValueError("Incomplete row pair")
    return result


def probe(repo):
    # Generate just the requested receiver. Its reflected row must use the same
    # original column permutation as the final representative archive.
    row, mirror = 27146, 27381
    ctx = recover.context(repo)
    values = recover.assemble(ctx, np.array([row]))[0]
    class ProbeRows:
        def __getitem__(self, ids):
            pair = {row: values, mirror: values[recover.MIRROR]}
            return np.stack([pair[i] for i in ids])
    prepare(repo, ProbeRows())
    proof.control_rows = lambda m, n: (row, mirror)
    records = []
    for receiver, first in [(row, 0), (mirror, 240)]:
        record, = proof.worker([receiver])
        fallback, = diagnostics[receiver]
        depths = fallback["depths"]
        if (fallback["first"] != first or len(depths) != 16 or min(depths) != 11
                or max(depths) != 13 or not record["continuous_controls"]):
            raise ValueError("The previously blocked proof did not exercise the expected fallback")
        records.append(dict(**record, fallback=fallback, l1_upper=row_bounds(record)))
    return dict(case=[5, 128, 256], core_m=0, target="3e-8", row_cap="1e-5",
                representative_sha256=sha256(values.tobytes()).hexdigest(), records=records)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    print(json.dumps(probe(parser.parse_args().repo), indent=2))
