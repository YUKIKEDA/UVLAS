"""Replay a checkpoint from the actual two-strip Case in a new process."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

with TemporaryDirectory() as directory:
    root = Path(directory)
    command = [sys.argv[1], "[.prescribed-checkpoint]"]
    subprocess.run(command, cwd=root, check=True)
    for step in (2, 4):
        if not (root / f"checkpoint-{step}" / "manifest.json").is_file():
            raise AssertionError(f"missing checkpoint {step}")
    (root / "restart").touch()
    subprocess.run(command, cwd=root, check=True)
    for part in ("plate", "wake"):
        expected = (root / f"continuous.{part}").read_bytes()
        if not expected or (root / f"resumed.{part}").read_bytes() != expected:
            raise AssertionError(f"resumed {part} differs")
