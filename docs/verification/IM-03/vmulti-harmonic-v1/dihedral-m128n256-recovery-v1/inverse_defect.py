"""Enclose all entries of I-Bq*Aq by integer products and directed subtraction."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import fcntl
from hashlib import sha256
import json
import math
import os
from pathlib import Path

from flint import arb
import numpy as np

import even_lu
import formal_lu
import recover
import verified_inverse_bound as bound

ROW = 256
COLUMN = 512
INNER = 4096


def scale(peak):
    if not math.isfinite(peak) or not peak > 0:
        raise ValueError("Expected a nonzero finite operator")
    shift = bound.WORD_BITS - math.frexp(peak)[1]
    if not 0 <= shift < 450:
        raise ValueError("Unrepresentable global scale")
    return shift


def quantized(values, shift):
    parts = []
    for axis in (values.real, values.imag):
        words = np.rint(np.ldexp(axis, shift))
        if not np.isfinite(words).all() or np.max(abs(words)) > 2**bound.WORD_BITS:
            raise ValueError("Inconsistent two-limb scale")
        parts.append(words.astype(np.int64))
    return parts


def enclose(left, right, row, col, shift, inner, cap):
    a, b = left[0].shape
    c, d = right[0].shape
    if b != c or not 1 <= inner <= INNER:
        raise ValueError("Inconsistent inner product range")
    diagonal = np.equal.outer(np.arange(row, row+a), np.arange(col, col+d)).astype(float)
    rl, rh = diagonal.copy(), diagonal
    il, ih = np.zeros_like(diagonal), np.zeros_like(diagonal)
    for k in range(0, b, inner):
        lhs = bound.digits([x[:, k:k+inner] for x in left])
        rhs = bound.digits([x[k:k+inner] for x in right])
        for i, lpart in enumerate(lhs):
            for j, rpart in enumerate(rhs):
                real, imag = bound.exact_product(lpart, rpart, cap)
                exponent = bound.BASE_BITS * (i+j) - shift
                rl, rh = bound.subtract_piece(rl, rh, real, exponent)
                il, ih = bound.subtract_piece(il, ih, imag, exponent)
    return rl, rh, il, ih


def certificate(n, shift_a, norm, defect, fold, age):
    if not all(t.is_finite() and t >= 0 for t in (norm, defect, fold, age)) or not norm > 0:
        raise ValueError("Invalid defect budget")
    quota = (n * arb(2)**(-shift_a) + n * bound.FLOOR).upper()
    result = dict(quantization_upper=str(quota), fold_upper=str(fold), age_upper=str(age),
                  quantized_defect_upper=str(defect), quantized_inverse_norm_upper=str(norm))
    for name, width in (("stored", quota), ("continuous", quota+fold+age)):
        eta = (defect+norm*width).upper()
        if not eta < 1:
            raise ValueError(f"Uncertified {name} defect")
        inverse = (norm / (1-eta)).upper()
        result[name] = dict(eta_upper=str(eta), inverse_norm_upper=str(inverse))
    return result


def inverse_rows(folder, n, begin, end):
    result = np.empty((end-begin, n), dtype="<c16")
    for i in range(0, n, even_lu.SLAB):
        data = np.load(folder / f"inverse-{i:05}.npy", mmap_mode="r", allow_pickle=False)
        result[:, i:i+even_lu.SLAB] = data[begin:end]
    return result


def peak(data):
    if not np.isfinite(data).all():
        raise ValueError("Nonfinite coefficient")
    return max(float(abs(data.real).max()), float(abs(data.imag).max()))


def audit_columns(folder, n):
    seal = folder / "columns-complete.json"
    record = json.loads(seal.read_bytes())
    parent = recover.digest(folder / "lu.json")
    records = []
    largest = 0.
    for i in range(0, n, even_lu.SLAB):
        path = folder / f"inverse-{i:05}.npy"
        end = min(n, i + even_lu.SLAB)
        item = dict(owner=parent, begin=i, end=end, sha256=recover.digest(path))
        if json.loads(path.with_suffix(".json").read_bytes()) != item:
            raise ValueError("Inverse slab or owner changed")
        records.append(item)
        largest = max(largest, peak(even_lu.array(path, n, end-i)))
    if record != dict(owner=parent, records=records):
        raise ValueError("Incomplete inverse coverage")
    return largest, recover.digest(seal)


def fingerprint(item):
    return sha256(json.dumps(item, sort_keys=True, allow_nan=False).encode()).hexdigest()


MAX_WORKERS = 4


def fill_group(batch, columns, n, col, sa, sb, inner, control):
    """Share each coefficient panel; only the caller touches controls and files."""
    def product(part, right, j):
        bound.binary64_environment()
        begin, left, _, _, cap = part
        return enclose(left, right, begin, j, sa+sb, inner, cap)

    with ThreadPoolExecutor(max_workers=len(batch)) as pool:
        for j in range(0, n, col):
            k = min(j+col, n)
            right = quantized(columns(j, k), sa)
            pending = [pool.submit(product, part, right, j) for part in batch]
            for part, pending_item in zip(batch, pending, strict=True):
                begin, _, widths, _, _ = part
                rl, rh, il, ih = pending_item.result()
                if control is not None:
                    control(begin, j, rl, rh, il, ih)
                widths[:, j:k] = bound.abs1_upper(np.maximum(abs(rl), abs(rh)),
                                                   np.maximum(abs(il), abs(ih)))


def produce(columns, folder, out, parent, n, row, col, inner, sa, sb, start, count, control):
    batch = []
    for begin in range(start, n, row):
        if len(batch) >= count or (out / f"rows-{begin:05}.json").exists():
            break
        last = min(n, begin+row)
        left = quantized(inverse_rows(folder, n, begin, last), sb)
        # 2 * 32768 * 2^38 is below 2^63, including the row sum.
        size = bound.from_quantized_norm(sb, left).upper()
        batch.append((begin, left, np.empty((last-begin, n), dtype=np.float64), size, [0]))
    if not batch:
        raise ValueError("Unexpected defect batch after exclusive admission")
    fill_group(batch, columns, n, col, sa, sb, inner, control)
    for begin, _, widths, size, cap in batch:
        raw = bound.positive_row_upper(widths)
        data = dict(begin=begin, end=begin+len(widths), owner=parent, norm=str(size),
                    defect=str(raw), cap=cap[0], widths_sha256=sha256(widths.tobytes()).hexdigest())
        recover.publish(out / f"rows-{begin:05}.json", dict(data=data, digest=fingerprint(data)))
    return len(batch)


def compute(columns, folder, out, n, source, age, limit, row=ROW, col=COLUMN, inner=INNER,
            control=None, workers=1):
    bound.binary64_environment()
    if not 0 < n <= recover.ROWS or not 0 < row <= ROW or not 0 < col <= COLUMN or limit < 0:
        raise ValueError("Invalid defect extent")
    if type(workers) is not int or not 1 <= workers <= MAX_WORKERS:
        raise ValueError("Invalid defect worker count")
    max_b, owner = audit_columns(folder, n)
    max_a = max(peak(columns(i, min(i+col, n))) for i in range(0, n, col))
    sa, sb = scale(max_a), scale(max_b)
    # Each sum giving the even entry has two rounded components. Bound each
    # by one ulp of the largest stored component, allowing for subnormals.
    fold = (2*n*(arb(max_a)*arb(2)**-52 + bound.FLOOR)).upper()
    identity = dict(source=source, inverse=owner, n=n, shift_a=sa, shift_b=sb, age=str(age),
                    tile=[row, col, inner], proof=recover.digest(Path(__file__)),
                    arithmetic=recover.digest(Path(bound.__file__)))
    ticket = out / "owner.json"
    if not ticket.exists() and any(out.iterdir()):
        raise ValueError("Unowned defect files")
    recover.publish(ticket, identity)
    parent = recover.digest(ticket)
    maximum, norm = arb(0), arb(0)
    records = []
    cap = [0]
    for begin in range(0, n, row):
        last = min(n, begin+row)
        path = out / f"rows-{begin:05}.json"
        if not path.exists():
            if (out / "summary.json").exists():
                raise ValueError("Missing sealed defect group")
            if not limit:
                return dict(complete=False, verified_rows=begin, elements=begin*n)
            limit -= produce(columns, folder, out, parent, n, row, col, inner, sa, sb, begin,
                             min(limit, workers), control)
        record = json.loads(path.read_bytes())
        data = record["data"]
        if (record["digest"] != fingerprint(data) or data["owner"] != parent
                or (data["begin"], data["end"]) != (begin, last)
                or not 0 <= data["cap"] < bound.LIMIT):
            raise ValueError("Invalid defect group")
        a, b = arb(data["defect"]), arb(data["norm"])
        if not a.is_finite() or not b.is_finite() or not (a >= 0 and b > 0):
            raise ValueError("Nonpositive or unresolved row budget")
        maximum = max(maximum, a.upper())
        norm = max(norm, b.upper())
        cap[0] = max(cap[0], data["cap"])
        records.append(record["digest"])
    if len(records) != len(list(out.glob("rows-*.json"))):
        raise ValueError("Unexpected defect group")
    result = dict(complete=True, elements=n*n, owner=parent, groups=fingerprint(records),
                  exact_integer_cap=cap[0], **certificate(n, sa, norm, maximum, fold, age))
    recover.publish(out / "summary.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("repo", "matrix", "proof", "even", "out"):
        parser.add_argument(name, type=Path)
    parser.add_argument("--groups", type=int, default=1)
    parser.add_argument("--workers", type=int, default=MAX_WORKERS)
    args = parser.parse_args()
    repo, matrix, proof, even, out = (p.resolve() for p in
                                     (args.repo, args.matrix, args.proof, args.even, args.out))
    if any(out.is_relative_to(p) or p.is_relative_to(out) for p in (repo, matrix, proof, even)):
        parser.error("Use a separate defect directory")
    if not (even / "columns-complete.json").is_file():
        raise ValueError("All inverse columns are required")
    out.mkdir(parents=True, exist_ok=True)
    lock = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        status = formal_lu.formal(repo, matrix, proof, even, 0, 0)
        if status["phase"] != "columns-complete":
            raise ValueError("Missing LU or inverse columns")
        age = arb(json.loads((proof / "summary.json").read_bytes())["l1_upper"]).upper()
        def columns(i, j):
            return formal_lu.panel(matrix / "q-half-48.npy", recover.ROWS, i, j)
        source = dict(matrix=recover.EXPECTED, proof=recover.digest(proof / "summary.json"))
        result = compute(columns, even, out, recover.ROWS, source, age, args.groups, workers=args.workers)
        print(json.dumps(result, indent=2))
    finally:
        os.close(lock)


if __name__ == "__main__":
    main()
