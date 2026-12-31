"""J1-D08, IO4-06. Resume one accepted equilibrium from a fresh process."""

import json
import shutil
import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def read_checkpoint(folder):
    files = {item.name: item.read_bytes() for item in folder.iterdir()}
    if set(files) != {
        "manifest.json",
        "chunk-flutter_anchor_v1_1.bin",
        "chunk-flutter_queue_v1.bin",
        "chunk-resume-budget-v1.bin",
        "chunk-execution_binding_v1.bin",
    }:
        raise AssertionError(f"unexpected checkpoint contents at {folder}")
    if sum(map(len, files.values())) > 4 << 20:
        raise AssertionError("checkpoint larger than fixture capacity")
    budget = struct.unpack("<4Q", files["chunk-resume-budget-v1.bin"])
    return budget, files["chunk-flutter_anchor_v1_1.bin"], files["chunk-flutter_queue_v1.bin"]


fixtures = Path(sys.argv[2])
base = json.loads((fixtures / "solve-flutter-free-plus.json").read_bytes())
extended = json.loads((fixtures / "solve-flutter-anchor-free-plus.json").read_bytes())
if base["resources"]["checkpoint_temporary_bytes"] != 1 << 20:
    raise AssertionError("unexpected original capacity")
base["resources"]["checkpoint_temporary_bytes"] = 4 << 20
if extended != base:
    raise AssertionError("the fixtures also differ outside the checkpoint capacity")
with TemporaryDirectory() as directory:
    root = Path(directory)
    command = [str(Path(sys.argv[1]).resolve()), "[.anchor-process]"]
    subprocess.run(command, cwd=root, check=True)
    restart = root / "resume"
    restart.mkdir()
    shutil.copytree(root / "checkpoint-7", restart / "checkpoint-7")
    (restart / "restart").touch()
    subprocess.run(command, cwd=restart, check=True)
    if (root / "visited").read_text().splitlines() != ["6", "7", "8"]:
        raise AssertionError("unexpected uninterrupted speeds")
    if (restart / "visited").read_text().splitlines() != ["8"]:
        raise AssertionError("wrong resumed speeds")
    before, _, _ = read_checkpoint(root / "checkpoint-7")
    continuous, anchor, queue = read_checkpoint(root / "checkpoint-8")
    resumed, actual, pending = read_checkpoint(restart / "checkpoint-8")
    if anchor != actual or queue != pending:
        raise AssertionError("final equilibrium or queue differs")
    for record in [continuous, resumed]:
        if not (
            0 < before[1] < record[1] < record[0] == before[0] == 3600 * 10**9
            and before[2] == record[2] == 1000
            and before[3] == 11
            and record[3] == 16
        ):
            raise AssertionError(f"time or iteration budget was reset: {before} -> {record}")
    print(f"before={before} continuous={continuous} resumed={resumed}")
    print(f"anchor={len(anchor)} queue={len(queue)}")
