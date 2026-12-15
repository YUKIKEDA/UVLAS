"""Independent unfolded action check using indexed binary64 integer products."""

import argparse
import json
import shutil
from pathlib import Path
from tempfile import TemporaryDirectory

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


def original_receivers(root):
    """Check the row association of each age proof without using the producer's index arrays."""
    matrix = root / "matrix"
    age = root / "age"
    parent = direct.digest(matrix / "ticket.json")
    owner = audit.fingerprint(direct.read(age / "owner.json"))
    summary = direct.read(age / "summary.json")
    if parent != direct.read(age / "owner.json")["matrix_owner"] or owner != summary["owner"]:
        raise ValueError("Incorrect parent for age certificate")
    seen = set()
    maximum = audit.arb(0)
    digest = audit.sha256()
    for g in range(512):
        block = direct.read(matrix / f"stored-{g // 4 * 64:05}.json")
        proof = direct.read(age / f"group-{g:04}.json")
        if (
            block["owner"] != parent
            or block["begin"] != g // 4 * 64
            or block["count"] != 64
            or proof["block"] != block["sha256"]
            or proof["owner"] != owner
            or proof["digest"] != audit.fingerprint(proof["rows"])
            or len(proof["rows"]) != 16
        ):
            raise ValueError("Wrong age block or coefficient owner")
        digest.update(bytes.fromhex(proof["digest"]))
        for j, row in enumerate(proof["rows"]):
            chord, local = divmod(16 * g + j, 64)
            if (
                row["row"] != 128 * chord + local
                or row["mirror"] != 128 * chord + 127 - local
                or len(row["l1_upper"]) != 2
            ):
                raise ValueError("Exchanged original receiver or mirror")
            seen.update([row["row"], row["mirror"]])
            for width in row["l1_upper"]:
                bound = audit.arb(width)
                if not bound >= 0 or not bound < audit.arb("1e-5"):
                    raise ValueError("Invalid age bound")
                maximum = max(maximum, bound.upper())
    if (
        seen != set(range(16384))
        or len(list(age.glob("group-*.json"))) != 512
        or not maximum.overlaps(audit.arb(summary["l1_upper"]))
    ):
        raise ValueError("Incomplete coverage or different age maximum")
    return digest.hexdigest()


def test_receipts(src):
    digest = original_receivers(src)
    with TemporaryDirectory() as folder:
        root = Path(folder)
        shutil.copytree(src / "age", root / "age")
        shutil.copytree(src / "matrix", root / "matrix", ignore=shutil.ignore_patterns("*.npy"))
        if original_receivers(root) != digest:
            raise ValueError("Copied receipts do not match")
        for name, key in [
            ("age/summary.json", "l1_upper"),
            ("age/group-0080.json", "digest"),
            ("matrix/stored-00000.json", "sha256"),
        ]:
            path = root / name
            original = path.read_bytes()
            changed = json.loads(original)
            changed[key] = "0"
            path.write_text(json.dumps(changed))
            try:
                original_receivers(root)
            except ValueError:
                path.write_bytes(original)
            else:
                raise ValueError("Corrupted receipt accepted")
    return digest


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
    return {
        "age_digest": test_receipts(root),
        "rows": selected,
        "integer_checks": total,
        "separated_wing_exchanges": total,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    print(json.dumps(check(parser.parse_args().root), sort_keys=True, indent=2))
