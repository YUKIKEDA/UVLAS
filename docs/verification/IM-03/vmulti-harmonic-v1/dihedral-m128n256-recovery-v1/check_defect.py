"""Compare every outward component with arbitrary-precision integer matrix products."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import sys
import tempfile

from flint import acb_mat, arb, fmpz_mat
import numpy as np

import assemble_positive as legacy
import even_lu
import inverse_defect as defect
import recover


def exact_words(a):
    # Independent exponent from the ratio of the maximum binary64 word.
    peak = max(float(abs(a.real).max()), float(abs(a.imag).max()))
    num, den = peak.as_integer_ratio()
    shift = 38 - (num.bit_length() - den.bit_length() + 1)
    def rounded(x):
        return round(Fraction.from_float(float(x)) * 2**shift)
    return shift, [fmpz_mat([[rounded(v) for v in row] for row in part])
                   for part in (a.real, a.imag)]


class Oracle:
    def __init__(self, a, b):
        sa, (ar, ai) = exact_words(a)
        sb, (br, bi) = exact_words(b)
        self.factor = 1 << (sa + sb)
        self.real = bi*ai - br*ar
        self.imag = -(bi*ar + br*ai)
        self.seen = np.zeros((len(b), a.shape[1]), dtype=bool)
        for i in range(min(self.seen.shape)):
            self.real[i, i] += self.factor

    def contains(self, lo, hi, value):
        left, denom_l = float(lo).as_integer_ratio()
        right, denom_r = float(hi).as_integer_ratio()
        if not left*self.factor <= value*denom_l or not value*denom_r <= right*self.factor:
            raise ValueError("Understated quantized defect")

    def check(self, start, col, rl, rh, il, ih):
        for i, j in np.ndindex(rl.shape):
            idx = (start+i, col+j)
            if self.seen[idx]:
                raise ValueError("Duplicate product")
            self.contains(rl[i, j], rh[i, j], int(self.real[idx]))
            self.contains(il[i, j], ih[i, j], int(self.imag[idx]))
            self.seen[idx] = True


def reject(action, phrase):
    try:
        action()
    except ValueError as error:
        if phrase in str(error):
            return
        raise
    raise ValueError(f"Control not rejected: {phrase}")


def check(root, a, dims):
    n = len(a)
    stage = root / f"even-{n}"
    out = root / f"defect-{n}"
    stage.mkdir()
    out.mkdir()
    owner = sha256(a.tobytes()).hexdigest()
    columns = lambda i, j: a[:, i:j]
    rhs = np.ones((n, 4), dtype=complex)
    even_lu.run(stage, owner, n, columns, rhs, rhs, 512, 256)
    b = np.hstack([np.load(p, allow_pickle=False) for p in sorted(stage.glob("inverse-*.npy"))])
    oracle = Oracle(a, b)

    def run(limit, control=None, workers=4):
        return defect.compute(columns, stage, out, n, owner, arb(0), limit, *dims, control, workers=workers)

    serial = root / f"serial-{n}"
    serial.mkdir()
    reference = defect.compute(columns, stage, serial, n, owner, arb(0), n, *dims)
    for bad in (0, -1, 5, True, 2.5):
        reject(lambda: run(1, workers=bad), "Invalid defect worker")

    def interruption(*args):
        raise ValueError("No public record during control")

    reject(lambda: run(n, interruption), "No public record")
    if list(out.glob("rows-*.json")):
        raise ValueError("Incomplete batch was published")
    partial = run(1, oracle.check)
    if partial["complete"] or partial["verified_rows"] != dims[0]:
        raise ValueError("Invalid partial coverage")
    first = out / "rows-00000.json"
    fixed = recover.digest(first)
    result = run(n, oracle.check)
    if (not oracle.seen.all() or result["elements"] != n*n or fixed != recover.digest(first)
            or not result["complete"] or run(0) != result):
        raise ValueError("Lost original element or inconsistent restart")

    def contents(folder):
        return {path.name: path.read_bytes() for path in folder.glob("*.json")}

    if reference != result or contents(serial) != contents(out):
        raise ValueError("Changed defect records after parallel resume")
    for workers in (2, 3, 4):
        comparison = root / f"parallel-{n}-{workers}"
        comparison.mkdir()
        defect.compute(columns, stage, comparison, n, owner, arb(0), n, *dims,
                       workers=workers)
        if contents(comparison) != contents(serial):
            raise ValueError("Changed groups in parallel calculation")

    def tamper(path, phrase):
        data = path.read_bytes()
        if path.suffix == ".json":
            record = json.loads(data)
            record["data"]["defect"] = "0"
            path.write_text(json.dumps(record))
        else:
            path.write_bytes(data[:-1]+bytes([data[-1]^1]))
        reject(lambda: run(0), phrase)
        path.write_bytes(data)
    tamper(first, "Invalid defect group")
    tamper(stage/"inverse-00000.npy", "Inverse slab or owner changed")
    reject(lambda: defect.certificate(n, 20, arb(1), arb(1), arb(0), arb(0)), "Uncertified stored")
    reject(lambda: defect.certificate(n, 20, arb(1), arb(0), arb(0), arb(1)), "Uncertified continuous")
    reject(lambda: oracle.contains(1., 2., 0), "Understated")
    reject(lambda: defect.quantized(np.array([1+0j]), 39), "Inconsistent")
    rejected = root / f"swapped-{n}"
    rejected.mkdir()
    reject(lambda: defect.compute(lambda i, j: a[::-1, i:j], stage, rejected, n, "swapped",
                                  arb(0), n, *dims), "Uncertified stored")
    return dict(n=n, checked_components=int(2*oracle.seen.sum()), rejected=13, serial_and_parallel_records=len(contents(serial)),
                input_sha256=owner, result=result)


def boundary():
    # Cross two full 4096-term blocks and a one-term tail with both complex
    # components nonzero. Separate integer products retain all cancellation.
    rng = np.random.default_rng(27146)
    def make(shape):
        return rng.uniform(-1., 1., shape) + 1j*rng.uniform(-1., 1., shape)
    a, b = make((8193, 5)), make((3, 8193))
    oracle = Oracle(a, b)
    cap = [0]
    intervals = defect.enclose(defect.quantized(b, 38), defect.quantized(a, 38),
                               0, 0, 76, 4096, cap)
    oracle.check(0, 0, *intervals)
    if not oracle.seen.all():
        raise ValueError("Lost an inner-boundary result")
    wrong = float(oracle.real[0, 0]) / oracle.factor + 1.
    reject(lambda: oracle.contains(wrong, wrong, int(oracle.real[0, 0])), "Understated")
    return dict(inner=8193, checked_components=30, cap=cap[0])


def main(repo):
    legacy.M, legacy.N, legacy.SIZE, legacy.CORE = 4, 16, 128, 0.
    legacy.prepare(repo, 5)
    left = np.arange(128).reshape(-1, 16)[:, :8].ravel()
    right = np.arange(128).reshape(-1, 16)[:, :7:-1].ravel()
    raw = legacy.form(left)[0]
    grid = raw[:, left] + raw[:, right]
    rng = np.random.default_rng(19)
    n = 518
    synthetic = (rng.standard_normal((n,n))+1j*rng.standard_normal((n,n)))/n + np.eye(n)
    with tempfile.TemporaryDirectory() as temp:
        root = Path(temp)
        physical = check(root, grid, (23, 29, 13))
        parallel = root / "four"
        parallel.mkdir()
        four = check(parallel, grid, (13, 17, 11))
        inverse = acb_mat(grid.tolist()).inv()
        ref = max(sum(abs(inverse[i, j]) for j in range(len(grid))).upper()
                  for i in range(len(grid)))
        if not ref < arb(physical["result"]["stored"]["inverse_norm_upper"]):
            raise ValueError("Independent ball inverse exceeds the stored inverse bound")
        physical["independent_acb_inverse_norm_upper"] = str(ref)
        return dict(scope="quantized defect against the stored operator; no supplied age error",
                    m4n16=physical, four_workers=four, boundary=boundary(),
                    split_518=check(root, synthetic, (256, 512, 127)))


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), indent=2))
