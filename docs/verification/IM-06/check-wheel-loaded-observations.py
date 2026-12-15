"""Verify the installed CLI and wheel on the same loaded Case as the recovery test."""

import argparse
import json
import runpy
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import _uvlas

SCRIPT = Path(__file__).resolve()
PUBLIC = runpy.run_path(str(SCRIPT.with_name("check-wheel-static-observations.py")))
HASHES = {
    "case.json": "e2be9d1e1d355c7e4206fb3aa02fddb60ee38714a731e68f1ccd3d985a93c81b",
    "observations.json": "e10124a3c93d89a4b086e26c116c83dbd4960f6cf57428b45ee0ba950d6ca96d",
    "requests.json": "72ba17f7828578fe0e12c9199e239e7512b9329b486fb6457f5565b72e98b64a",
}


def read_result(cli, role, folder, build, source_sha256):
    result = folder / "results"
    files = {f.name: f.read_bytes() for f in result.iterdir()}
    # Cross-read each report through the other installed entry.
    for name, flag, keyword in (
        ("status.json", [], {}),
        ("resolved-case.json", ["--resolved-case"], {"resolved_case": True}),
        ("provenance.json", ["--provenance"], {"provenance": True}),
    ):
        if role == "cli":
            reply = _uvlas.inspect_result(result, **keyword)
            assert reply.ok and reply.value == files[name]
        else:
            data = subprocess.check_output([cli, "inspect", result, *flag], timeout=90)
            assert data == files[name]
    status = json.loads(files["status.json"])
    provenance = json.loads(files["provenance.json"])
    assert provenance["build"] == build
    assert status["provenance_sha256"] == PUBLIC["digest"](files["provenance.json"])
    assert provenance["resolved_case_sha256"] == PUBLIC["digest"](files["resolved-case.json"])
    assert provenance["original_case"]["sha256"] == source_sha256
    return files


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cli", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    cli = args.cli.resolve(strict=True)
    PUBLIC["verify_installation"](cli)
    fixture = PUBLIC["fixture_functions"](cli)
    check = fixture["StaticRun"]()
    source, pressure, reference = fixture["uniaxial_plate"]()
    folders = {role: args.work / role for role in ("cli", "python")}
    data = {"case.json": source, "observations.json": reference}
    if not args.verify_only:
        args.work.mkdir()
        for folder in folders.values():
            folder.mkdir()
            for name, content in data.items():
                (folder / name).write_bytes(content)
    request = fixture["requests"](folders["cli"] / "case.json")
    data["requests.json"] = fixture["encode"](request)
    assert {name: PUBLIC["digest"](content) for name, content in data.items()} == HASHES
    exact = check.check_loaded_reference(source, pressure, reference, request)
    if not args.verify_only:
        with ThreadPoolExecutor(max_workers=2) as pool:
            tasks = []
            for role, folder in folders.items():
                (folder / "requests.json").write_bytes(data["requests.json"])
                tasks.append(pool.submit(PUBLIC["solve"], folder, role, cli, None))
            for task in tasks:
                task.result()
    build = json.loads(subprocess.check_output([cli, "--build-info"], timeout=90))
    outputs = {}
    for role, folder in folders.items():
        for name, content in data.items():
            assert (folder / name).read_bytes() == content
        outputs[role, "run"] = read_result(cli, role, folder, build, HASHES["case.json"])
    checked = check.check_loaded_run(outputs, exact, source)
    assert set(checked) == {
        "status.json",
        "resolved-case.json",
        "provenance.json",
        "observations.csv",
    }
    print("Checked nine components", PUBLIC["digest"](checked["observations.csv"]))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    main()
