"""J1-D07, J1-D08. New processes resume the two-branch synthetic group scans."""

import json
import shutil
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory


def checkpoint(path, number):
    directory = path / f"checkpoint-{number}"
    manifest = json.loads((directory / "manifest.json").read_bytes())
    names = {"execution_environment_v1", "flutter_queue_v1", "flutter_scan_v1_1"}
    if number >= 2:
        names.add("flutter_scan_v1_2")
    for index in range(1, number + 1):
        names.update({f"flutter_point_v1_{index}", f"flutter_regular_v1_{index}"})
    expected = names | {"resume-budget-v1", "execution_binding_v1"}
    if {item["name"] for item in manifest["chunks"]} != expected:
        raise AssertionError(directory)
    data = {key: (directory / f"chunk-{key}.bin").read_bytes() for key in names}
    budget = struct.unpack("<4Q", (directory / "chunk-resume-budget-v1.bin").read_bytes())
    return manifest["fingerprints"], data, budget


def run(binary, inputs, path, cut):
    stem = inputs / "solve-flutter-visit-group-free-zero"
    shutil.copyfile(stem.with_suffix(".json"), path / "case.json")
    shutil.copyfile(stem.with_suffix(".si"), path / "source.si")
    if cut:
        (path / "restart").write_text(str(cut), encoding="ascii")
    subprocess.run([binary, "[.flutter-group-process]"], cwd=path, check=True)
    if (path / "visited").read_text().splitlines() != [str(i) for i in range(cut + 1, 5)]:
        raise AssertionError(f"wrong visit order at cut {cut}")
    result = (path / "intervals").read_bytes()
    if not result:
        raise AssertionError("empty group report")
    return result


def compare(binary, inputs, root):
    reference = run(binary, inputs, root, 0)

    def resume(cut):
        path = root / f"restart-{cut}"
        path.mkdir()
        name = f"checkpoint-{cut}"
        shutil.copytree(root / name, path / name)
        prior = checkpoint(root, cut)
        if run(binary, inputs, path, cut) != reference:
            raise AssertionError(f"group intervals differ at cut {cut}")
        if checkpoint(path, cut) != prior:
            raise AssertionError(f"changed saved state at cut {cut}")
        elapsed = prior[2][1]
        for step in range(cut + 1, 5):
            ids, data, (seconds, spent, limit, used) = checkpoint(path, step)
            original, direct, budget = checkpoint(root, step)
            if (
                ids != original
                or data != direct
                or (seconds, limit, used) != (budget[0], *budget[2:])
            ):
                raise AssertionError(f"state differs at cut {cut}, step {step}")
            if not elapsed < spent <= seconds:
                raise AssertionError(f"elapsed time not carried over at cut {cut}, step {step}")
            elapsed = spent

    with ThreadPoolExecutor(max_workers=2) as pool:
        list(pool.map(resume, range(1, 5)))


if __name__ == "__main__":
    with TemporaryDirectory() as directory:
        compare(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(), Path(directory))
