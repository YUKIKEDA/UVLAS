"""V-STATE, V-USE, IO4-04/05/06: move solved reports, not binary compatibility."""

import argparse
import hashlib
import importlib
import json
import runpy
import shutil
import struct
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

SCRIPT = Path(__file__).resolve()
ROLES = ("cli", "python")


def elf_image(path):
    # Linux x86-64. Reconstruct the immutable PT_LOAD streams directly from
    # the ELF file, independently of the runtime loader and UVLAS code.
    data = path.read_bytes()
    assert data[:6] == b"\x7fELF\x02\x01"
    (start,) = struct.unpack_from("<Q", data, 32)
    stride, count = struct.unpack_from("<HH", data, 54)
    assert stride == 56
    digest = hashlib.sha256(b"uvlas.checkpoint.runtime-elf-image/1")
    for index in range(count):
        kind, flags, offset, address, _, size = struct.unpack_from(
            "<II4Q", data, start + index * stride
        )
        if kind == 1 and flags & 6 == 4:
            assert offset + size <= len(data)
            digest.update(struct.pack("<3Q", address, flags, size))
            digest.update(data[offset : offset + size])
    return digest.digest()


def recorded_image(folder):
    image = (folder / "checkpoint-7/chunk-environment-runtime-images.bin").read_bytes()
    assert len(image) == 26 * 8 and int.from_bytes(image[:8], "little") == 1
    return image[8:40]


def collect(args):
    # Run only in the source environment. Never load the fixture extension
    # into the destination Python process.
    script = SCRIPT.parents[3] / "tests/python/test_loaded_import.py"
    sys.argv = [str(script), str(args.extension.parent), str(args.cli)]
    source = runpy.run_path(str(script))
    assert Path(source["STATIC"]["uvlas"].__file__).resolve() == args.extension
    images = {"cli": elf_image(args.cli), "python": elf_image(args.extension)}
    args.work.mkdir()
    test = source["LoadedImport"]("test_moved_checkpoint")
    test.setUp()
    try:
        test.test_moved_checkpoint()
        for kind in source["IMPORTS"]:
            for role in ROLES:
                name = f"{kind}-{role}"
                moved = test.root / f"moved-{name}"
                folder = args.work / name
                source["inputs"](folder, kind)
                assert source["files"](moved / "input") == {
                    k: v for k, v in source["files"](folder).items() if k != "requests.json"
                }
                requests = json.loads((folder / "requests.json").read_bytes())
                requests["quantities"].reverse()
                assert (
                    source["STATIC"]["encode"](requests) == (moved / "requests.json").read_bytes()
                )
                shutil.copytree(moved / "checkpoint-7", folder / "checkpoint-7")
                shutil.copytree(test.root / f"report-{name}", folder / "results")
                assert recorded_image(folder) == images[role]
    finally:
        test.doCleanups()


PYTHON = """import _uvlas as api
reply = api.resume("checkpoint-7", case="input/case.json", si_requirements="requests.json")
assert not reply.ok
assert reply.failure.operation.name == "Recover"
assert reply.failure.code.name == "CheckpointIncompatible", reply.failure.code
assert reply.diagnostic == "checkpoint recovery", reply.diagnostic
"""


def snapshot(folder):
    return {
        p.relative_to(folder): p.read_bytes() if p.is_file() else None for p in folder.rglob("*")
    }


def reject(cli, folder, role):
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        shutil.copytree(folder / "checkpoint-7", root / "checkpoint-7")
        inputs = root / "input"
        inputs.mkdir()
        for item in folder.iterdir():
            if item.is_file() and item.name != "requests.json":
                shutil.copyfile(item, inputs / item.name)
        requests = json.loads((folder / "requests.json").read_bytes())
        requests["quantities"].reverse()
        (root / "requests.json").write_bytes(json.dumps(requests, separators=(",", ":")).encode())
        before = snapshot(root)
        command = (
            [
                cli,
                "resume",
                "checkpoint-7",
                "--case",
                "input/case.json",
                "--si-requirements",
                "requests.json",
            ]
            if role == "cli"
            else [sys.executable, "-I", "-c", PYTHON]
        )
        proc = subprocess.run(command, cwd=root, capture_output=True, timeout=7300, check=False)
        assert proc.returncode == (6 if role == "cli" else 0), (proc.returncode, proc.stderr)
        assert not proc.stdout
        assert proc.stderr.rstrip() == (b"resume: checkpoint recovery" if role == "cli" else b""), (
            proc.stderr
        )
        assert snapshot(root) == before
        print(folder.name, "rejected", flush=True)


def check(args):
    _uvlas = importlib.import_module("_uvlas")

    wheel = runpy.run_path(str(SCRIPT.with_name("check-wheel-imported-plate.py")))
    public = wheel["PUBLIC"]
    public["verify_installation"](args.cli)
    build = json.loads(subprocess.check_output([args.cli, "--build-info"], timeout=90))
    imported = public["fixture_functions"](args.cli, "test_loaded_import.py")
    assert imported["STATIC"]["uvlas"] is _uvlas
    check_import = imported["LoadedImport"]()
    static = imported["STATIC"]["StaticRun"]()
    images = {"cli": elf_image(args.cli), "python": elf_image(Path(_uvlas.__file__))}
    reports = {}
    folders = {}
    rhs = {}
    for kind in wheel["INPUTS"]:
        for role in ROLES:
            folder = args.work / f"{kind}-{role}"
            folders[kind, role] = folder
            wheel["check_inputs"](folder, kind)
            saved = imported["files"](folder / "checkpoint-7")
            rhs[kind, role] = static.check_loaded_rhs(saved)
            assert rhs[kind, role] == rhs["gmsh", "cli"]
            assert recorded_image(folder) != images[role]
            source = (folder / "case.json").read_bytes()
            reference = (folder / "observations.json").read_bytes()
            requests = json.loads((folder / "requests.json").read_bytes())
            expected = static.check_loaded_reference(
                source,
                imported["STATIC"]["uniaxial_plate"]()[1],
                reference,
                requests,
                expected_count=275 if kind == "gmsh" else 273,
            )
            report = wheel["detached_result"](args.cli, role, folder, build, kind)
            wheel["check_ledger"](report, requests)
            static.check_loaded_result(report, expected, source, checkpoint="7")
            reports[kind, role] = report
            assert report == reports[kind, "cli"]
            assert report["observations.csv"] == reports["gmsh", "cli"]["observations.csv"]
            print(folder.name, recorded_image(folder).hex(), images[role].hex(), flush=True)

    for (kind, role), report in reports.items():
        other = "gmsh" if kind == "nastran" else "nastran"
        with tempfile.TemporaryDirectory() as tmp:
            result = Path(tmp) / "results"
            shutil.copytree(folders[kind, role] / "results", result)
            check_import.check_inspection(role, result, report, reports[other, role])
    if not args.reports_only:
        with ThreadPoolExecutor(max_workers=4) as pool:
            jobs = [
                pool.submit(reject, args.cli, path, role) for (_, role), path in folders.items()
            ]
            for job in jobs:
                job.result()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("cli", type=Path)
    parser.add_argument("work", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--collect", dest="extension", type=Path)
    mode.add_argument("--reports-only", action="store_true")
    args = parser.parse_args()
    args.cli = args.cli.resolve(strict=True)
    if args.extension:
        args.extension = args.extension.resolve(strict=True)
        collect(args)
    else:
        check(args)
