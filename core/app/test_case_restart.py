"""FD-08, IO4-06. Exercise Python Case ownership with an independent container."""

import hashlib
import importlib
import json
import os
import struct
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

sys.path[:0] = sys.argv[1:3]
uvlas = importlib.import_module("uvlas")
_restart_probe = importlib.import_module("_restart_probe")


def checkpoint(root, value):
    folder = root / "保存先" / "checkpoint-9"
    folder.mkdir(parents=True)
    payload = struct.pack("<Q", value)
    (folder / "chunk-sample.bin").write_bytes(payload)
    groups = ("model", "basis", "material", "constraint", "algorithm", "precision", "version")
    manifest = {
        "schema": "uvlas.checkpoint/1",
        "byte_order": "little",
        "fingerprints": {name: f"{i:02x}" * 32 for i, name in enumerate(groups, 1)},
        "chunks": [
            {
                "name": "sample",
                "dtype": "u64",
                "shape": [1],
                "bytes": 8,
                "sha256": hashlib.sha256(payload).hexdigest(),
            }
        ],
    }
    encoded = json.dumps(manifest).encode()
    (folder / "manifest.json").write_bytes(encoded)
    return hashlib.sha256(encoded).hexdigest()


def exercise(parent):
    root = parent / "case"
    other = parent / "other"
    document = json.loads(Path(sys.argv[3]).read_bytes())
    document["restart"] = {
        "directory": "unused/../保存先\\checkpoint-9",
        "manifest_sha256": checkpoint(root, 123),
        "compatibility": "same_environment_bitwise",
        "budget": [],
    }
    checkpoint(other, 456)
    case_file = root / "case.json"
    case_file.write_text(json.dumps(document), encoding="utf-8")
    disk = uvlas.load_case(case_file).value
    memory = uvlas.case_from_dict(document, reference_root=root).value
    unrooted = uvlas.case_from_dict(document).value
    document["restart"]["directory"] = "../checkpoint-9"
    invalid = uvlas.case_from_dict(document, reference_root=root).value
    os.chdir(other)
    if sys.platform.startswith("linux"):
        root.rename(parent / "original")
        checkpoint(root, 789)
    for source in (disk, memory):
        if _restart_probe.read(source) != struct.pack("<Q", 123):
            raise RuntimeError("lost the original acquisition root")
    for source in (unrooted, invalid):
        if _restart_probe.read(source) != uvlas.FailureCode.InvalidInput:
            raise RuntimeError("accepted a missing root or an escape")


if __name__ == "__main__":
    original = Path.cwd()
    with TemporaryDirectory(prefix="uvlas-case-") as folder:
        try:
            exercise(Path(folder))
        finally:
            os.chdir(original)
