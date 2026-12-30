"""J1-D08, IO4-06. Compare all continuation cuts in fresh processes."""

import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def snapshot(folder):
    return {p.name: p.read_bytes() for p in folder.iterdir()}


with TemporaryDirectory() as directory:
    root = Path(directory)
    command = [str(Path(sys.argv[1]).resolve()), "[.flutter-process]"]
    subprocess.run(command, cwd=root, check=True)
    final = snapshot(root / "checkpoint-13")
    required = {
        "manifest.json",
        "chunk-flutter_queue_v1.bin",
        "chunk-flutter_critical_v1.bin",
        "chunk-oscillators.bin",
    }
    if final.keys() != required:
        raise AssertionError(f"unexpected checkpoint files: {sorted(final)}")
    for cut in range(14):
        path = root / f"restart-{cut}"
        path.mkdir()
        shutil.copytree(root / f"checkpoint-{cut}", path / f"checkpoint-{cut}")
        (path / "restart").write_text(str(cut), encoding="ascii")
        subprocess.run(command, cwd=path, check=True)
        if snapshot(path / "checkpoint-100") != final:
            raise AssertionError(f"checkpoint differs at cut {cut}")
        if (path / "visited").read_text().splitlines() != [str(i) for i in range(6 + cut, 19)]:
            raise AssertionError(f"wrong visit order at cut {cut}")
