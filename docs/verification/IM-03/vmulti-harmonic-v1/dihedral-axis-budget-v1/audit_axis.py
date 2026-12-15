"""Independent unfolded action check using indexed binary64 integer products."""

import argparse
import json
from pathlib import Path

import audit_formal as audit
import coefficients
import compare_direct as direct
import compare_grids
import numpy as np
from flint import ctx


def audit_rows(root, m, n, ids):
    # Start from the original full load and prescribed velocity, without the folded RHS.
    _, _, _, _, rhs, loads, *_ = audit.geometry.geometry(coefficients.REPO, m, n)
    size = 2 * m * n
    q = root / "matrix/q-half-48.npy"
    matrix = np.load(q, mmap_mode="r", allow_pickle=False)
    x, z = (np.load(root / f"even/{key}.npy", allow_pickle=False) for key in ("primal", "dual"))
    if matrix.shape != (size // 2, size) or x.shape != z.shape or x.shape != (size // 2, 4):
        raise ValueError("Missing original matrix or solution")
    if any(array.dtype != np.complex128 for array in (matrix, x, z)):
        raise ValueError("Invalid solution encoding")

    # Unfold each original column by whole strips instead of the solver's permutation array.
    def unfold(v):
        a = v.reshape(-1, n // 2)
        return np.column_stack((a, a[:, ::-1])).ravel()

    primal = [audit.words(unfold(x[:, j])) for j in range(4)]
    dual = [audit.words(unfold(z[:, j])) for j in range(4)]
    owner = direct.digest(root / "actions/ticket.json")
    checks = 0
    for i in ids:
        section, k = divmod(i, n)
        reflected = n - 1 - k
        row = matrix[section * (n // 2) + min(k, reflected)]
        if k >= n // 2:
            row = row.reshape(-1, n)[:, ::-1].ravel()
        column = np.column_stack(
            (
                matrix[:, i].reshape(-1, n // 2),
                matrix[:, section * n + reflected].reshape(-1, n // 2)[:, ::-1],
            )
        ).ravel()
        first = i // 128 * 128
        receipt = direct.read(root / f"actions/original-{first:05}.json")
        data = receipt["data"]
        if (
            data["parent"] != owner
            or receipt["digest"] != audit.fingerprint(data)
            or data["begin"] != first
            or data["stage"] != "original"
        ):
            raise ValueError("Wrong action receipt")
        value = data["values"][i - first]
        if value["row"] != i:
            raise ValueError("Exchanged receiver")
        for key, samples, solution, load, divide in (
            ("primal", row, primal, [rhs[i, j] for j in range(4)], 1),
            ("dual", column, dual, [loads[j, i] for j in range(4)], 2),
        ):
            words = audit.words(samples)
            products = [audit.dot(words, v) / divide for v in solution]
            for j in range(4):
                residual = audit.finite_complex(value[key][j])
                if not residual.contains(load[j] - products[j]) or residual.overlaps(
                    load[j] - products[j ^ 2]
                ):
                    raise ValueError(("Incorrect integer control", i, key, j))
                checks += 1
    return checks


def check(root):
    compare_grids.qualify(root)
    if audit.bulk_digest(root / "matrix/q-half-48.npy") != coefficients.COARSE_SHA:
        raise ValueError("Wrong coefficient archive")
    lu = direct.read(root / "even/lu.json")
    for key in ("primal", "dual"):
        if audit.bulk_digest(root / f"even/{key}.npy") != lu[key]:
            raise ValueError("Wrong solution")
    selected = [0, 127, 6785, 6785 ^ 127, 8192, 8319, 16256, 16383]
    with ctx.workprec(256):
        total = audit_rows(root, 64, 128, selected)
    return {"rows": selected, "integer_checks": total, "separated_wing_exchanges": total}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(check(parser.parse_args().root), sort_keys=True, indent=2))
