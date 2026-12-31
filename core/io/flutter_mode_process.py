"""J1-D07, IO4-06. Restore previously checked modes without replaying the action."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def snapshot(folder: Path) -> dict[str, bytes]:
    return {p.name: p.read_bytes() for p in folder.iterdir()}


with TemporaryDirectory() as directory:
    root = Path(directory)
    binary = Path(sys.argv[1]).resolve()
    subprocess.run([binary, "[.mode-write]"], cwd=root, check=True)
    original = snapshot(root / "checkpoint-4")
    if original.keys() != {"manifest.json", "chunk-flutter_modes_v1_4.bin"}:
        raise AssertionError(f"unexpected checkpoint files: {sorted(original)}")
    subprocess.run([binary, "[.mode-read]"], cwd=root, check=True)
    if snapshot(root / "checkpoint-5") != original:
        raise AssertionError("restored modes or manifest changed")
