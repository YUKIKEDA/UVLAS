"""Compare the complete second endpoint after a fresh-process restart."""

import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def main() -> None:
    binary = Path(sys.argv[1]).resolve(strict=True)
    with TemporaryDirectory(prefix="uvlas-j1-") as folder:
        path = Path(folder)
        for case in ("Write continuous J1 images", "Resume J1 from the first image"):
            subprocess.run([binary, case], cwd=path, check=True)
        expected = (path / "continuous.bin").read_bytes()
        if not expected or expected != (path / "resumed.bin").read_bytes():
            raise RuntimeError("J1 endpoint changed across processes")


if __name__ == "__main__":
    main()
