"""Factor the sealed even V-MULTI matrix and save its numerical inverse columns."""
import argparse
import fcntl
import json
import os
from pathlib import Path

import numpy as np

import age_blocks
import age_proof
import even_lu
import recover


def right_sides(repo):
    proof = age_proof.proof
    ref, _, _, _, rhs, loads, *_, mirror = proof.geometry(repo, recover.M, recover.N)
    b = proof.phase.centered(rhs)
    load = proof.phase.centered(loads).T
    left = recover.LEFT
    if not np.array_equal(mirror, recover.MIRROR):
        raise ValueError("Invalid grid permutation")
    for matrix in (b, load):
        if not np.array_equal(matrix[left], matrix[mirror[left]]):
            raise ValueError("Drive or load violates even symmetry")
    wings, _, _, direct, _ = ref.received_context(5, recover.M, recover.N)
    if not np.max(abs(b-direct)) < 1e-12:
        raise ValueError("Independent original drives differ")
    # Exercise the physical load action on all panels, including both wings.
    gamma = np.random.default_rng(19).standard_normal((len(left), 4)) * (1+2j)
    full = np.empty_like(b)
    full[left] = full[mirror[left]] = gamma
    observed = np.vstack([ref.loads(w, part)[[2, 4]] for w, part in
                          zip(wings, np.split(full, 2), strict=True)])
    expected = (2 * load[left]).T @ gamma
    if not np.allclose(observed, expected, rtol=1e-10, atol=1e-10):
        raise ValueError("Independent four-output load action differs")
    return b[left], 2 * load[left]


def panel(path, n, first, end):
    # Touch only the two mirrored column ranges in each 64-row mapping. The
    # complete 32 GiB original archive must never share the LU address space.
    result = np.empty((n, end-first), dtype="<c16")
    left = recover.LEFT[first:end]
    right = recover.MIRROR[left]
    for start in range(0, n, recover.BLOCK):
        count = min(n-start, recover.BLOCK)
        values = np.memmap(path, mode="r", dtype="<c16", shape=(count, recover.COUNT),
                           offset=len(recover.npy_header()) + start * recover.BYTES)
        result[start:start+count] = values[:, left] + values[:, right]
    return result


def formal(repo, matrix, proof, out, max_panels, max_slabs):
    sealed = matrix / "q-half-48.npy"
    summary = proof / "summary.json"
    if not sealed.is_file() or not summary.is_file():
        raise ValueError("Both full coefficient and all-row age seals are required")
    evidence = json.loads(summary.read_bytes())
    if (evidence["complete"] is not True or evidence["archive_sha256"] != recover.EXPECTED
            or evidence["verified_rows"] != recover.COUNT):
        raise ValueError("Different continuous enclosure")
    with sealed.open("rb") as stream:
        age_blocks.certify(repo, matrix, proof, stream, 0, 1)
    owner = dict(id="V-MULTI-D5-M128-N256-even", archive=recover.EXPECTED,
                 age=recover.digest(summary), driver=recover.digest(Path(__file__)))
    rhs, loads = right_sides(repo)
    return even_lu.run(out, owner, recover.ROWS, lambda i, j: panel(sealed, recover.ROWS, i, j),
                       rhs, loads, max_panels, max_slabs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "matrix", "proof", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--panels", type=int, default=1)
    parser.add_argument("--slabs", type=int, default=1)
    args = parser.parse_args()
    repo, matrix, proof, out = (p.resolve() for p in (args.repo, args.matrix, args.proof, args.out))
    if any(out.is_relative_to(p) or p.is_relative_to(out) for p in (repo, matrix, proof)):
        parser.error("Use a separate directory for the LU and inverse")
    out.mkdir(parents=True, exist_ok=True)
    lock = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        print(json.dumps(formal(repo, matrix, proof, out, args.panels, args.slabs), indent=2))
    finally:
        os.close(lock)


if __name__ == "__main__":
    main()
