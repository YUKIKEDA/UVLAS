"""V-USE, IO4-01/02/04: verify installed external mesh runs and detached reports."""

import argparse
import json
import runpy
import subprocess
import tempfile
import unittest
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import _uvlas

LOADED = runpy.run_path(str(Path(__file__).with_name("check-wheel-loaded-observations.py")))
PUBLIC = LOADED["PUBLIC"]

# Same immutable input bytes as the two imported recovery examples.
INPUTS = {
    "gmsh": {
        "case.json": "10eb2d0ea675f2c830dc8ace74c99e533da6f81b40a5ed6c4ca935ebaf999f8e",
        "observations.json": "2bae2b89ec740d3289dfeb2ea84eca1183980b3ef3106426310d40adbcab9701",
        "plate-gmsh.json": "7ac4d0774987fd2a7ce2d82025548dee9b7692b77c36ad46597cd13ba2743997",
        "plate.msh": "3640763ff0adf5ffc26ab020f320c7b3ad5c1d4598d42cc3c9b58ea37a8f9860",
        "requests.json": "12e75355851809de8aff20169ac1db4a7ee9cce0d229d6144042472994e4f70b",
    },
    "nastran": {
        "case.json": "99d27745d96ff40f8d89d251fe6ad5d7977d6435421b6b2c0e2a6e932cc82a91",
        "observations.json": "09e102308f84d4934f8052d9e94a3c22001b15ca85d55f4094336c14fba04534",
        "plate-nastran.json": "4190ce8578915732ccdca3b8aff645335a954fe41013519d22174be27cc2980e",
        "plate.bdf": "6915b8316e160fedf9997f2b247a9c3bb434f4746eeece05f775d7ac878829c4",
        "requests.json": "7bf1afc96b37bb824fdfe9c98056bc7d7c1e5c3df97491e325bed30a23456ac8",
    },
}


def check_inputs(folder, kind):
    observed = {p.name: PUBLIC["digest"](p.read_bytes()) for p in folder.iterdir() if p.is_file()}
    assert observed == INPUTS[kind], (folder, observed)


def check_ledger(files, requests):
    ledger = json.loads(files["resolved-case.json"])
    original = ledger["original_case_utf8"].encode()
    assert len(original) == requests["source_byte_count"]
    assert PUBLIC["digest"](original) == requests["source_sha256"]
    rows = [
        {"path": item["path"], "dimension": item["dimension"], **item["requirements"]}
        for item in ledger["quantities"]
    ]
    assert rows == requests["quantities"]


def detached_result(cli, role, folder, build, kind):
    # Preserve the original output. Inspect a copy after detaching it from the
    # Case, sidecar, observation reference and SI document.
    with tempfile.TemporaryDirectory() as temporary:
        root = Path(temporary)
        result = root / "results"
        source = folder / "results"
        assert {item.name for item in source.iterdir()} == {
            "status.json",
            "provenance.json",
            "resolved-case.json",
            "observations.csv",
        }
        result.mkdir()
        for path in source.iterdir():
            assert path.is_file() and not path.is_symlink()
            (result / path.name).write_bytes(path.read_bytes())
        files = LOADED["read_result"](cli, role, root, build, INPUTS[kind]["case.json"])
        for name in ("resolved-case.json", "provenance.json"):
            path = result / name
            path.write_bytes(files[name] + b" ")
            response = subprocess.run(
                [cli, "inspect", result], check=False, capture_output=True, timeout=90
            )
            assert response.returncode == 6 and not response.stdout
            reply = _uvlas.inspect_result(result)
            assert not reply.ok and reply.failure.code == _uvlas.FailureCode.InvalidInput
            path.write_bytes(files[name])
        return files


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cli", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    cli = args.cli.resolve(strict=True)
    PUBLIC["verify_installation"](cli)
    build = json.loads(subprocess.check_output([cli, "--build-info"], timeout=90))
    imported = PUBLIC["fixture_functions"](cli, "test_loaded_import.py")
    check = imported["STATIC"]["StaticRun"]()
    mismatch = unittest.TestSuite(
        imported["LoadedImport"](test)
        for test in ("test_thickness_mismatch", "test_material_mismatch")
    )
    if not unittest.TextTestRunner().run(mismatch).wasSuccessful():
        raise SystemExit("An inconsistent import was not handled as specified")
    folders = {
        (kind, role): args.work / f"{kind}-{role}" for kind in INPUTS for role in ("cli", "python")
    }
    if not args.verify_only:
        args.work.mkdir()
        for (kind, _), folder in folders.items():
            imported["inputs"](folder, kind)
            check_inputs(folder, kind)
        with ThreadPoolExecutor(max_workers=len(folders)) as pool:
            jobs = [
                pool.submit(PUBLIC["solve"], folder, role, cli, None)
                for (_, role), folder in folders.items()
            ]
            for job in jobs:
                job.result()
    csv = {}
    for kind in INPUTS:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / kind
            source, pressure, reference, requests = imported["inputs"](path, kind)
            check_inputs(path, kind)
        exact = check.check_loaded_reference(
            source, pressure, reference, requests, expected_count=275 if kind == "gmsh" else 273
        )
        outputs = {}
        for role in ("cli", "python"):
            folder = folders[kind, role]
            check_inputs(folder, kind)
            files = detached_result(cli, role, folder, build, kind)
            check_ledger(files, requests)
            outputs[role, "run"] = files
        result = check.check_loaded_run(outputs, exact, source)
        csv[kind] = result["observations.csv"]
        print(kind, len(requests["quantities"]), PUBLIC["digest"](csv[kind]))
    assert csv["gmsh"] == csv["nastran"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    main()
