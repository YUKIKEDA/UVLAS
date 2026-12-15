"""Cross-check original row coverage and selected complex actions with integer sums."""

import argparse
import json
from hashlib import file_digest, sha256
from pathlib import Path

import certify_dihedral as geometry
import compare_direct as direct
import numpy as np
from flint import acb, arb, ctx

ROWS = 65536
PICKS = (0, 255, 27146, 27146 ^ 255, 32768, 33023, 65280, 65535)


def fingerprint(data):
    payload = json.dumps(data, sort_keys=True, allow_nan=False).encode()
    return sha256(payload).hexdigest()


def bulk_digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def validate_input(run):
    matrix = run / "matrix"
    q = matrix / "q-half-48.npy"
    halves = np.load(q, allow_pickle=False, mmap_mode="r")
    if halves.shape != (ROWS // 2, ROWS) or halves.dtype != np.complex128:
        raise ValueError("Wrong coefficient shape")
    if not halves.flags.c_contiguous or q.stat().st_size != halves.offset + halves.nbytes:
        raise ValueError("Unexpected coefficient layout")
    with q.open("rb") as stream:
        seal = sha256(stream.read(halves.offset))
    source = direct.digest(matrix / "ticket.json")
    age = run / "age"
    owner = fingerprint(direct.read(age / "owner.json"))
    rows = sha256()
    for start in range(0, ROWS // 2, 64):
        block = halves[start : start + 64]
        seal.update(block)
        digest = sha256(block).hexdigest()
        receipt = {"begin": start, "count": 64, "owner": source, "sha256": digest}
        if direct.read(matrix / f"stored-{start:05}.json") != receipt:
            raise ValueError("Wrong coefficient block")
        for offset in range(start, start + 64, 16):
            record = direct.read(age / f"group-{offset // 16:04}.json")
            expected = [i // 128 * 256 + i % 128 for i in range(offset, offset + 16)]
            data = record["rows"]
            if (
                record["owner"] != owner
                or record["block"] != digest
                or record["digest"] != fingerprint(data)
                or [row["row"] for row in data] != expected
                or [row["mirror"] for row in data] != [i ^ 255 for i in expected]
                or any(len(row["l1_upper"]) != 2 for row in data)
            ):
                raise ValueError("Unexpected age proof")
            rows.update(bytes.fromhex(record["digest"]))
    if seal.hexdigest() != direct.MATRIX_SHA:
        raise ValueError("Wrong coefficient archive")
    even = run / "even"
    lu = direct.read(even / "lu.json")
    for name in ("primal", "dual"):
        if bulk_digest(even / f"{name}.npy") != lu[name]:
            raise ValueError("Wrong folded solution")
    columns = direct.read(even / "columns-complete.json")
    parent = direct.digest(even / "lu.json")
    for start, item in zip(range(0, ROWS // 2, 128), columns["records"], strict=True):
        path = even / f"inverse-{start:05}.npy"
        expected = {
            "begin": start,
            "end": start + 128,
            "owner": parent,
            "sha256": bulk_digest(path),
        }
        if item != expected or direct.read(path.with_suffix(".json")) != expected:
            raise ValueError("Wrong inverse slab")
    folder = run / "defect"
    parent = direct.digest(folder / "owner.json")
    groups = []
    for start in range(0, ROWS // 2, 256):
        item = direct.read(folder / f"rows-{start:05}.json")
        body = item["data"]
        if (
            body["begin"] != start
            or body["end"] != start + 256
            or body["owner"] != parent
            or item["digest"] != fingerprint(body)
        ):
            raise ValueError("Wrong inverse product block")
        groups.append(item["digest"])
    if fingerprint(groups) != direct.read(folder / "summary.json")["groups"]:
        raise ValueError("Mismatch in the inverse product records")
    return rows.hexdigest()


def integers(values):
    pairs = [float(x).as_integer_ratio() for x in values]
    bits = max(q.bit_length() for _, q in pairs) - 1
    return [p << (bits + 1 - q.bit_length()) for p, q in pairs], bits


def multiply(x, y):
    a, e = x
    b, f = y
    product = sum(i * j for i, j in zip(a, b, strict=True))
    return arb(product) * arb(2) ** (-e - f)


def dot(row, column):
    a, b = row
    c, d = column
    return acb(multiply(a, c) - multiply(b, d), multiply(a, d) + multiply(b, c))


def words(values):
    return integers(values.real), integers(values.imag)


def reference(repo, run):
    _, _, _, _, rhs, loads, *_ = geometry.geometry(repo, 128, 256)
    matrix = np.load(run / "matrix/q-half-48.npy", allow_pickle=False, mmap_mode="r")
    x, z = (np.load(run / f"even/{name}.npy", allow_pickle=False) for name in ("primal", "dual"))
    if matrix.shape != (ROWS // 2, ROWS) or x.shape != (ROWS // 2, 4) or z.shape != x.shape:
        raise ValueError("Unexpected matrix or solution dimensions")
    if any(a.dtype != np.complex128 for a in (matrix, x, z)):
        raise ValueError("Expected complex binary64")
    # Recover original indices with explicit panel and mirrored span numbers.
    span = np.arange(ROWS) % 256
    address = np.arange(ROWS) // 256 * 128 + np.minimum(span, 255 - span)
    with ctx.workprec(256):
        primal = [words(x[address, j]) for j in range(4)]
        dual = [words(z[address, j]) for j in range(4)]
        samples = {}
        for index in PICKS:
            row = matrix[address[index]]
            if span[index] >= 128:
                row = row.reshape(-1, 256)[:, ::-1].ravel()
            column = np.where(span < 128, matrix[address, index], matrix[address, index ^ 255])
            a, b = words(row), words(column)
            # The unfolded dual is exactly one half on each side of the reflection.
            p = [rhs[index, j] - dot(a, primal[j]) for j in range(4)]
            d = [loads[j, index] - dot(b, dual[j]) / 2 for j in range(4)]
            # Exchange main and tail responses while keeping the actual drive
            # and load on the right hand side. No extra products are needed.
            wrong_p = [p[j ^ 2] + rhs[index, j] - rhs[index, j ^ 2] for j in range(4)]
            wrong_d = [d[j ^ 2] + loads[j, index] - loads[j ^ 2, index] for j in range(4)]
            samples[index] = (p, wrong_p), (d, wrong_d)
    return samples


def finite_complex(value):
    box = acb(arb(value["real"]), arb(value["imag"]))
    if not box.is_finite():
        raise ValueError("Unresolved archived vector")
    return box


def check(run, samples):
    direct.qualified(run)
    folder = run / "actions"
    owner = direct.digest(folder / "ticket.json")
    root = sha256()
    seen = set()
    exchanges = 0
    with ctx.workprec(256):
        for stage, size in (("original", ROWS), ("tail", ROWS // 2)):
            files = sorted(folder.glob(f"{stage}-*.json"))
            if len(files) != size // 128:
                raise ValueError("Wrong record count")
            for begin, path in zip(range(0, size, 128), files, strict=True):
                record = direct.read(path)
                data = record["data"]
                if (
                    record["digest"] != fingerprint(data)
                    or data["parent"] != owner
                    or data["stage"] != stage
                    or data["begin"] != begin
                    or len(data["values"]) != 128
                ):
                    raise ValueError("Wrong formal record")
                root.update(bytes.fromhex(record["digest"]))
                for i, value in enumerate(data["values"], begin):
                    if stage == "tail":
                        index, action, errors, size_bound, remainder = value
                        if (
                            index != (i // 128) * 256 + i % 128
                            or len(action) != 4
                            or len(errors) != 4
                        ):
                            raise ValueError("Wrong tail owner or dimensions")
                        for term in action:
                            finite_complex(term)
                        for term in [*errors, size_bound, remainder]:
                            width = arb(term)
                            if not width.is_finite() or not width >= 0:
                                raise ValueError("Invalid tail enclosure")
                        continue
                    if value["row"] != i or any(len(value[k]) != 4 for k in ("primal", "dual")):
                        raise ValueError("Wrong original sample")
                    if i not in samples:
                        for term in value["primal"] + value["dual"]:
                            finite_complex(term)
                        continue
                    seen.add(i)
                    for key, (expected, wrong) in zip(("primal", "dual"), samples[i], strict=True):
                        for j, row in enumerate(value[key]):
                            box = finite_complex(row)
                            if not box.contains(expected[j]):
                                raise ValueError(("Missing independent residual", i, key, j))
                            if box.overlaps(wrong[j]):
                                raise ValueError(("Unresolved wing exchange", i, key, j))
                            exchanges += 1
    if seen != set(PICKS):
        raise ValueError("Incomplete sampled actions")
    return {
        "rows": ROWS,
        "reflected_tail": ROWS // 2,
        "record_digest": root.hexdigest(),
        "selected_rows": list(PICKS),
        "integer_dot_controls": len(PICKS) * 8,
        "residual_exchanges_separated": exchanges,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("repo", type=Path)
    cli.add_argument("run", type=Path)
    args = cli.parse_args()
    ages = validate_input(args.run)
    summary = check(args.run, reference(args.repo, args.run))
    summary["age_digest"] = ages
    print(json.dumps(summary, indent=2, sort_keys=True))
