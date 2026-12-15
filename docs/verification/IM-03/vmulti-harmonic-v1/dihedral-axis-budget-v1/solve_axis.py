"""Solve and enclose all four drives and four duals of a sealed coarse grid."""

import argparse
import fcntl
import json
import os
from contextlib import ExitStack, contextmanager
from pathlib import Path

import age_blocks
import coefficients
import even_lu
import formal_lu
import inverse_defect
import numpy as np
import original_actions as actions
import recover


@contextmanager
def locked(folder):
    if folder.is_symlink():
        raise ValueError("Linked stage directory")
    folder.mkdir(exist_ok=True)
    fd = os.open(folder, os.O_DIRECTORY | os.O_RDONLY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield folder
    finally:
        os.close(fd)


def solve(root):
    with ExitStack() as stack:
        matrix, age, even, defect, out = (
            stack.enter_context(locked(root / s))
            for s in ("matrix", "age", "even", "defect", "actions")
        )
        sealed = matrix / "q-half-48.npy"
        proof = age / "summary.json"
        if not (matrix / "archive.json").is_file() or not proof.is_file() or not sealed.is_file():
            raise ValueError("Both coefficient and age seals required")
        coefficients.matrix(matrix, 0, recover.EXPECTED)
        repo = coefficients.REPO
        with sealed.open("rb") as stream:
            age_blocks.certify(repo, matrix, age, stream, 0, 1)
        record = json.loads(proof.read_bytes())
        if (
            record["complete"] is not True
            or record["verified_rows"] != recover.COUNT
            or record["archive_sha256"] != recover.EXPECTED
        ):
            raise ValueError("Different continuous enclosure")
        width = actions.bounds.upper(record["l1_upper"])
        n = recover.ROWS

        def columns(i, j):
            return formal_lu.panel(sealed, n, i, j)

        owner = {
            "id": f"V-MULTI-D5-M{recover.M}-N{recover.N}-even",
            "archive": recover.EXPECTED,
            "age": recover.digest(proof),
            "driver": recover.digest(Path(__file__)),
        }
        rhs, loads = formal_lu.right_sides(repo)
        lu = even_lu.run(even, owner, n, columns, rhs, loads, n, n)
        if lu["phase"] != "columns-complete":
            raise ValueError("Unresolved inverse columns")
        print("All inverse columns complete", flush=True)
        source = {"matrix": recover.EXPECTED, "proof": recover.digest(proof)}
        result = inverse_defect.compute(columns, even, defect, n, source, width, n, workers=2)
        if result["complete"] is not True or result["elements"] != n * n:
            raise ValueError("Incomplete inverse enclosure")
        print("All inverse elements checked", flush=True)
        k = actions.bounds.upper(result["stored"]["inverse_norm_upper"])
        delta = (width + actions.bounds.upper(result["fold_upper"])).upper()
        x, z = (np.load(even / f"{name}.npy", allow_pickle=False) for name in ("primal", "dual"))
        data = actions.geometry.geometry(repo, recover.M, recover.N)
        original = actions.Original(sealed, recover.M, recover.N)
        receipt, _, _ = actions.certify(
            data, original, x, z, k, delta, out, recover.digest(defect / "summary.json")
        )
        print("Verified rows", receipt["rows"], "observables", len(receipt["observations"]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    root = p.parse_args().root.resolve()
    if root.is_relative_to(coefficients.REPO) or coefficients.REPO.is_relative_to(root):
        p.error("Use a separate output root")
    coefficients.configure(64, 128)
    recover.EXPECTED = coefficients.COARSE_SHA
    solve(root)


if __name__ == "__main__":
    main()
