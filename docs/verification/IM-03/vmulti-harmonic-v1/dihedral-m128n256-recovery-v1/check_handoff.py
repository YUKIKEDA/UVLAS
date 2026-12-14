"""Process-local M4/N16 handoff exercise. Never accepts a formal campaign path."""
from contextlib import redirect_stdout
from hashlib import sha256
import io
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np

import advance
import age_blocks
import assemble_positive
import formal_lu
import inverse_defect
import original_actions
import recover


def snapshot(root):
    return {p.relative_to(root): recover.digest(p) for p in root.rglob("*") if p.is_file()}


def check_output(repo, root, raw):
    # Expand both wings without the production folded solver or its tile lookup.
    a = np.empty((128, 128), dtype=complex)
    for i, row in enumerate(raw):
        band, local = divmod(i, 8)
        a[16 * band + local] = row
        a[16 * band + 15 - local] = row.reshape(8, 16)[:, ::-1].reshape(-1)
    full = original_actions.phase.ball_matrix(a)
    _, _, _, _, rhs, loads, *_ = original_actions.geometry.geometry(repo, 4, 16)
    truth = loads * full.solve(rhs)
    receipt = json.loads((root / "actions/observations.json").read_bytes())
    if receipt["rows"] != 128 or len(receipt["observations"]) != 16:
        raise ValueError("Unexpected physical coverage")
    ratios = []
    for index, record in enumerate(receipt["observations"]):
        i, j = divmod(index, 4)
        center = original_actions.bounds.complex_ball(record["finite_center"])
        radius = original_actions.bounds.upper(record["finite_radius"])
        error = abs(center - truth[i, j]).upper()
        if not error < radius or not abs(center - truth[i, (j + 1) % 4]).lower() > radius:
            raise ValueError("Incorrect finite load or insensitive drive")
        ratios.append(float(error / radius))
    return max(ratios)


def exercise(repo, root):
    # This script runs in a fresh process. Keep all reduced dimensions local to
    # this process; the independently assembled physical matrix pins its digest.
    recover.M, recover.N = 4, 16
    recover.COUNT, recover.ROWS = 128, 64
    recover.BYTES, recover.BLOCK = 2048, 64
    recover.LEFT = np.flatnonzero(np.arange(128) % 16 < 8)
    recover.MIRROR = np.arange(128).reshape(8, 16)[:, ::-1].ravel()
    recover.PROBES = np.array([0, 17, 64])
    recover.TE = np.r_[48:64, 112:128]
    age_blocks.TOTAL = 4
    assemble_positive.M, assemble_positive.N = 4, 16
    assemble_positive.SIZE, assemble_positive.CORE = 128, 0.
    assemble_positive.prepare(repo, 5)
    raw = assemble_positive.form(recover.LEFT)[0]
    recover.EXPECTED = sha256(recover.npy_header() + raw.tobytes()).hexdigest()
    matrix, age = root / "matrix", root / "age"
    matrix.mkdir()
    age.mkdir()
    recover.campaign(recover.context(repo), matrix, 1, False)
    with (matrix / "q-half-48.npy").open("rb") as stream:
        age_blocks.certify(repo, matrix, age, stream, 0, 1)

    def dispatch(sh, mode, *args):
        if sh == "replay.sh":
            fn, argv = recover.main, [repo, mode, *args]
        elif sh == "prove.sh":
            fn = age_blocks.main
            argv = [repo, *args[:2], "--groups", age_blocks.TOTAL, "--workers", "1"]
        else:
            fn = {"run": formal_lu.main, "defect": inverse_defect.main,
                  "actions": original_actions.main}[mode]
            argv = [repo, *args]
        with patch.object(sys, "argv", [sh, *map(str, argv)]):
            fn()

    advance.advance(root, dispatch)
    ratio = check_output(repo, root, raw)
    files = snapshot(root)
    advance.advance(root, dispatch)
    if snapshot(root) != files:
        raise ValueError("Replaying the chain changed evidence")
    path = root / "even/inverse-00000.npy"
    with path.open("r+b") as f:
        f.seek(-1, 2)
        last = f.read(1)
        f.seek(-1, 2)
        f.write(bytes([last[0] ^ 1]))
    try:
        advance.advance(root, dispatch)
    except ValueError as exc:
        if "Conflicting receipt: inverse-00000.json" not in str(exc):
            raise
    else:
        raise ValueError("Changed inverse accepted")
    if snapshot(root / "actions") != {
            k.relative_to("actions"): v for k, v in files.items() if k.parts[0] == "actions"}:
        raise ValueError("Upstream rejection changed the accepted outputs")
    return dict(case=[5, 4, 16], rows=128, matrix_sha256=recover.EXPECTED,
                finite_outputs_checked=16, exchanged_drives_rejected=16,
                max_distance_over_radius=ratio, identical_files=len(files),
                inverse_corruption_rejected=True)


if __name__ == "__main__":
    # The formal runner prints a fixed formal row count. Only emit the verified
    # reduced extent and checks of this isolated exercise.
    with TemporaryDirectory() as tmp, redirect_stdout(io.StringIO()):
        report = exercise(Path(sys.argv[1]).resolve(), Path(tmp))
    print(json.dumps(report, indent=2))
