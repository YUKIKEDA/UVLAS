"""Continue the existing campaign once, with process locks and verified handoffs."""
import argparse
from contextlib import contextmanager
import fcntl
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np

import recover

HERE = Path(__file__).resolve().parent


@contextmanager
def exclusive(directory, wait=False):
    fd = os.open(directory, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(fd, fcntl.LOCK_EX | (0 if wait else fcntl.LOCK_NB))
        yield
    finally:
        os.close(fd)


def check_owner(run):
    matrix, age = run / "matrix", run / "age"
    for folder in (matrix, age, run/"even", run/"defect", run/"actions"):
        if folder.is_symlink():
            raise ValueError("Unexpected redirected campaign stage")
    ticket = matrix/"ticket.json"
    if json.loads(ticket.read_bytes()) != dict(
            id="V-MULTI-D5-M128-N256-Q48", expected_sha256=recover.EXPECTED,
            script_sha256=recover.digest(HERE/"recover.py"), wake_sha256=recover.WAKE,
            numpy=np.__version__, block_rows=recover.BLOCK):
        raise ValueError("Unexpected formal coefficient owner")
    if json.loads((age/"owner.json").read_bytes()) != dict(
            matrix_owner=recover.digest(ticket), runner=recover.digest(HERE/"age_blocks.py"),
            proof=recover.digest(HERE/"age_proof.py"), group=16, target="3e-8", row_cap="1e-5"):
        raise ValueError("Age proof belongs to another matrix")
    # Reserve the unfinished matrix, factors and inverse and allow 4 GiB for records.
    remaining = 68 * 2**30
    for folder in (matrix, run/"even"):
        remaining -= sum(p.stat().st_size for p in folder.glob("*.npy"))
    available = shutil.disk_usage(run).free
    if available < remaining:
        raise ValueError("Insufficient storage for remaining stages")
    print(f"Owners verified. Available {available} bytes, additional budget {remaining} bytes.",
          flush=True)


def dispatch(*command):
    print("Starting", *command, flush=True)
    env = dict(os.environ)
    env["PATH"] = str(Path(sys.executable).parent) + os.pathsep + env["PATH"]
    subprocess.run([HERE / command[0], *command[1:]], check=True, env=env)


def advance(run, execute=dispatch):
    matrix, age, even, defect, actions = [run/x for x in
                                        ("matrix", "age", "even", "defect", "actions")]
    with exclusive(run):
        check_owner(run)
        print("Waiting for existing age worker lock to close", flush=True)
        with exclusive(age, wait=True):
            check_owner(run)
            committed = len(list(matrix.glob("stored-*.json")))
            covered = len(list(age.glob("group-*.json")))
        # At most one extra snapshot before the full seal. The runner verifies
        # every coefficient hash and skips every previously certified group.
        if covered < 4*committed and committed < 512:
            execute("prove.sh", "run", matrix, age, "--groups", "2048", "--workers", "3")
        print("Waiting for the coefficient writer to close", flush=True)
        with exclusive(matrix, wait=True):
            check_owner(run)
            if not (matrix/"archive.json").is_file() or not (matrix/"q-half-48.npy").is_file():
                raise ValueError("Interrupted coefficient generation; resume the matrix first")
        execute("replay.sh", "verify", "--out", matrix)
        execute("prove.sh", "run", matrix, age, "--groups", "2048", "--workers", "3")
        if not (age/"summary.json").is_file():
            raise ValueError("Incomplete continuous proof")
        execute("solve.sh", "run", matrix, age, even, "--panels", "512", "--slabs", "256")
        if not (even/"columns-complete.json").is_file():
            raise ValueError("Incomplete inverse")
        execute("solve.sh", "defect", matrix, age, even, defect, "--groups", "128")
        if not (defect/"summary.json").is_file():
            raise ValueError("Uncertified inverse")
        execute("solve.sh", "actions", matrix, age, even, defect, actions)
        result = json.loads((actions/"observations.json").read_bytes())
        if result["rows"] != recover.COUNT or len(result["observations"]) != 16:
            raise ValueError("Incomplete outputs")
        print("Verified 65536 original rows and 16 outputs", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    (check_owner if args.check else advance)(args.run.resolve())
