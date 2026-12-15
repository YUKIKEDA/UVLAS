"""Run the complete chain against a direct physical-space solve on a separate grid."""

import io
from contextlib import redirect_stdout
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

import age_axis
import assemble_positive
import check_handoff
import coefficients
import recover
import solve_axis


def reject(action, reason):
    try:
        action()
    except ValueError as error:
        if reason not in str(error):
            raise
    else:
        raise ValueError("Invalid input accepted")


def check(root):
    coefficients.configure(4, 16)
    assemble_positive.M, assemble_positive.N = 4, 16
    assemble_positive.SIZE, assemble_positive.CORE = 128, 0.0
    assemble_positive.prepare(coefficients.REPO, 5)
    raw = assemble_positive.form(recover.LEFT)[0]
    recover.EXPECTED = sha256(recover.npy_header() + raw.tobytes()).hexdigest()
    matrix = root / "matrix"
    matrix.mkdir()
    coefficients.matrix(matrix, 1, recover.EXPECTED)
    reject(lambda: solve_axis.solve(root), "Both coefficient and age seals required")
    age_axis.certify(root, 2, 10)
    solve_axis.solve(root)
    ratio = check_handoff.check_output(coefficients.REPO, root, raw)
    before = check_handoff.snapshot(root)
    age_axis.certify(root, 1, 10)
    solve_axis.solve(root)
    if before != check_handoff.snapshot(root):
        raise ValueError("Replay changed evidence")
    for name, reason in [
        ("even/inverse-00000.npy", "Conflicting receipt"),
        ("matrix/q-half-48.npy", "Receipt mismatch"),
    ]:
        path = root / name
        data = path.read_bytes()
        path.write_bytes(data[:-1] + bytes([data[-1] ^ 1]))
        reject(lambda: solve_axis.solve(root), reason)
        path.write_bytes(data)
        if before != check_handoff.snapshot(root):
            raise ValueError("Rejection changed evidence")
    return len(before), ratio


if __name__ == "__main__":
    with TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
        count, ratio = check(Path(tmp))
    print("Unchanged files", count, "Maximum distance over radius", ratio)
