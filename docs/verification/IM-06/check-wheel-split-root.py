"""V-USE, IO4-02, FD-09: compare moved dictionary observations with an installed file run."""

import argparse
import json
import runpy
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from contextlib import chdir
from decimal import Decimal
from fractions import Fraction
from pathlib import Path

import _uvlas as uvlas

LOADED = runpy.run_path(str(Path(__file__).with_name("check-wheel-loaded-observations.py")))
PUBLIC = LOADED["PUBLIC"]
# Same four byte sequences as the direct run before installing this wheel.
INPUTS = {
    "cli/case.json": "2b30b448f8f18d6879723aa0f8341d9f381f73563c31511afc2fd2b2c68c7960",
    "cli/additional.json": "8dc6411fc12f1a3472cf4642767bb367fb0c59d8d49d266f4e02dc85e14a4ae5",
    "cli/primary.json": "8958f5dcc3eace2e330db25e9c863faa2fb5a44a0ee6af33ca89e263892e2190",
    "caller/requests.json": "6d49c113e97b826c68d8222778524acd0eaf2b493ce19f082399f39e2284dfe0",
}


def verify_roots(work, source, references):
    document = json.loads(source, parse_float=Decimal)
    for path, fingerprint in INPUTS.items():
        assert PUBLIC["digest"]((work / path).read_bytes()) == fingerprint
    # Valid same-named files exist in the caller. The dictionary must
    # neither infer a root nor fall back to the caller on either mismatch.
    with chdir(work / "cli"):
        missing = uvlas.case_from_dict(document)
        assert not missing.ok and missing.failure.code == uvlas.FailureCode.InvalidInput
        for changed, index in (("additional.json", 0), ("primary.json", 2)):
            with tempfile.TemporaryDirectory() as folder:
                for name, data in references.items():
                    (Path(folder) / name).write_bytes(data + (b" " if name == changed else b""))
                denied = uvlas.case_from_dict(document, reference_root=folder)
                assert not denied.ok and denied.failure.code == uvlas.FailureCode.InvalidInput
                assert denied.diagnostic == (
                    f"reference SHA-256 mismatch at /observations/{index}"
                    "/comparison/reference/source"
                )
    for role in ("input", "caller", "moved"):
        root = work / role
        for name in ("primary.json", "additional.json"):
            assert (root / name).read_bytes() == b"invalid"
        denied = uvlas.case_from_dict(document, reference_root=root)
        assert not denied.ok and denied.failure.code == uvlas.FailureCode.InvalidInput
        assert (
            denied.diagnostic
            == "reference SHA-256 mismatch at /observations/0/comparison/reference/source"
        )
        if role != "caller":
            assert (root / "requests.json").read_bytes() == b"invalid"
        if role != "moved":
            assert not (root / "results").exists()


def execute(cli, work, fixture, source, references):
    work.mkdir()
    folder = work / "input"
    cli_root = work / "cli"
    cwd = work / "caller"
    for directory in (folder, cli_root, cwd):
        directory.mkdir()
    for name, data in references.items():
        (folder / name).write_bytes(data)
        (cli_root / name).write_bytes(data)
    (cli_root / "case.json").write_bytes(source)
    document = json.loads(source, parse_float=Decimal)
    with chdir(work):
        result = uvlas.case_from_dict(document, reference_root="input")
    assert result.ok, result.diagnostic
    owner = result.value
    document.clear()
    request = fixture["owned_requests"](owner)
    assert request["source_sha256"] == PUBLIC["digest"](source)
    assert len(request["quantities"]) == 322
    moved = folder.rename(work / "moved")
    folder.mkdir()
    for directory in (folder, moved, cwd):
        for name in references:
            (directory / name).write_bytes(b"invalid")
    (moved / "requests.json").write_bytes(b"invalid")
    (folder / "requests.json").write_bytes(b"invalid")
    path = cwd / "requests.json"
    path.write_bytes(fixture["encode"](request))
    with chdir(cwd), ThreadPoolExecutor(max_workers=1) as pool:
        other = pool.submit(
            subprocess.check_output,
            [cli, "run", "case.json", "--si-requirements", "../caller/requests.json"],
            cwd=cli_root,
            timeout=7300,
        )
        reply = uvlas.run(owner, si_requirements="requests.json")
        assert reply.ok, reply.diagnostic
        assert reply.value == (moved / "results/status.json").read_bytes()
        assert other.result() == b""


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("cli", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    cli = args.cli.resolve(strict=True)
    work = args.work.resolve()
    PUBLIC["verify_installation"](cli)
    fixture = PUBLIC["fixture_functions"](cli)
    case, references = fixture["split_displacement_references"]()
    source = fixture["encode"](case)
    if not args.verify_only:
        execute(cli, work, fixture, source, references)
    verify_roots(work, source, references)
    build = json.loads(subprocess.check_output([cli, "--build-info"], timeout=90))
    for name, data in references.items():
        assert (work / "cli" / name).read_bytes() == data
    assert (work / "cli/case.json").read_bytes() == source

    def read(role, folder):
        return LOADED["read_result"](cli, role, work / folder, build, PUBLIC["digest"](source))

    files = read("cli", "cli")
    assert files == read("python", "moved")
    assert json.loads(files["status.json"])["completed"]
    assert set(files) == {
        "observations.csv",
        "provenance.json",
        "resolved-case.json",
        "status.json",
    }
    assert json.loads(files["resolved-case.json"])["original_case_utf8"].encode() == source
    # Explicit five-column expectations from the unloaded plate. Neither
    # inspect entry validates the CSV or certifies the comparison decisions.
    errors = fixture["StaticRun"]().split_csv_errors(files, references)
    assert errors == {
        ("2", 0): (0, Fraction(1, 8), True, True),
        ("2", 1): (Fraction(11, 10**11), Fraction(1, 8), True, False),
        ("31", 0): (Fraction(1, 10**10), Fraction(1, 8), True, True),
        ("31", 2): (Fraction(1, 10), Fraction(3, 32), False, False),
        ("17", 1): (Fraction(1, 8), Fraction(1, 8), True, False),
    }
    print(
        "Checked nine components and five comparisons", PUBLIC["digest"](files["observations.csv"])
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    main()
