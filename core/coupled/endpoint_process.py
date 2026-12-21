"""Compare the complete second endpoint after a fresh-process restart."""

import hashlib
import json
import math
import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def verify_outputs(path: Path) -> None:
    manifest = json.loads((path / "manifest.json").read_bytes())
    names = [c["name"] for c in manifest["chunks"]]
    if names != sorted(set(names)) or len(names) != 106:
        raise RuntimeError("unexpected output table")
    if {f"chunk-{n}.bin" for n in names} != {p.name for p in path.glob("chunk-*")}:
        raise RuntimeError("chunk set mismatch")
    for c in manifest["chunks"]:
        payload = (path / f"chunk-{c['name']}.bin").read_bytes()
        if len(payload) != c["bytes"] or len(payload) != math.prod(c["shape"]) * 8:
            raise RuntimeError("shape or length mismatch")
        if hashlib.sha256(payload).hexdigest() != c["sha256"]:
            raise RuntimeError("incorrect chunk hash")
    if struct.unpack("<Q", (path / "chunk-j1_quality_recovered.bin").read_bytes()) != (1,):
        raise RuntimeError("missing discrete recovery quality")
    record = (path / "chunk-execution_budget_ns_iterations_v1.bin").read_bytes()
    version, ns, count, used, iterations, digest = struct.unpack("<5Q32s", record)
    if (version, ns, count, iterations) != (1, 3600000000000, 20, 19):
        raise RuntimeError("incorrect execution limits")
    if not 6000000000 <= used < ns:
        raise RuntimeError("incorrect execution budget")
    if digest != hashlib.sha256((path / "first.bin").read_bytes()).digest():
        raise RuntimeError("budget refers to a different endpoint")
    for word in ("hi", "lo"):
        data = (path / f"chunk-j1_dh_gamma_m2_s2_{word}.bin").read_bytes()
        if not math.isfinite(struct.unpack("<d", data)[0]):
            raise RuntimeError("invalid circulation derivative")


def main() -> None:
    binary = Path(sys.argv[1]).resolve(strict=True)
    with TemporaryDirectory(prefix="uvlas-j1-") as folder:
        path = Path(folder)
        for case in ("Write continuous J1 images", "Resume J1 from the first image"):
            subprocess.run([binary, case], cwd=path, check=True)
        verify_outputs(path)
        expected = (path / "continuous.bin").read_bytes()
        if not expected or expected != (path / "resumed.bin").read_bytes():
            raise RuntimeError("J1 endpoint changed across processes")


if __name__ == "__main__":
    main()
