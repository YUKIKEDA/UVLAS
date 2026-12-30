"""Freeze PERF-FL-01/2 while retaining the exact version-one evidence inputs."""

import argparse
import hashlib
import json
from collections.abc import Iterator
from pathlib import Path

import perf_inputs as base

REVISION = base.A5.with_name("practical-acceptance-mesh.md")
SERIES = (base.SERIES[0], (16, 5), *base.SERIES[1:])


def select(prepared: Iterator[tuple[int, int, int]]) -> tuple[int, int]:
    """Accept only a contiguous prefix of successful product preparations."""
    for expected in SERIES:
        row = next(prepared, ())
        if (
            len(row) != 3
            or any(type(x) is not int for x in row)
            or row[:2] != expected
            or not 0 < row[2] < 2**63
        ):
            raise ValueError("missing or invalid prepare result")
        if 95000 <= row[2] <= 105000:
            return expected
    raise ValueError("no admissible mesh; revise and freeze before solving")


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate(directory: Path, capacities: Path | None = None) -> None:
    data = base.plan()
    data["version"] = "PERF-FL-01/2"
    data["mesh_revision_sha256"] = digest(REVISION)
    data["candidates"].insert(
        1, {"span_chord": (16, 5), "beam_segments": 16, "patches": base.divisions(16, 5)}
    )
    for ordinal, item in enumerate(data["candidates"], 1):
        item["ordinal"] = ordinal
    air = {
        name: tuple(reversed(skin["air_chord_span"]))
        for name, skin in data["model"]["skins"].items()
    }
    directory.mkdir(parents=True, exist_ok=False)
    hashes = {"generator": digest(Path(__file__)), "base_generator": digest(Path(base.__file__))}

    def write(name, payload, *, ending="\n", **options):
        path = directory / name
        path.write_bytes((json.dumps(payload, allow_nan=False, **options) + ending).encode())
        hashes[name] = digest(path)

    write("input.json", data, indent=2)
    write("air.json", list(base.grids(air)), indent=2)
    storage = {"stages": base.STAGES, "arrays": base.ARRAYS, "requires": base.REQUIRED}
    write("storage.json", storage, indent=2)
    for item in data["candidates"]:
        name = f"patches-{item['ordinal']:02}.json"
        write(name, list(base.grids(item["patches"])), ending="", separators=(",", ":"))
    if capacities:
        inputs = json.loads(capacities.read_bytes())
        write("live.json", {"input": inputs, "result": base.ledger(inputs)}, indent=2)
    (directory / "digests.json").write_bytes((json.dumps(hashes, indent=2) + "\n").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("--capacities", type=Path)
    args = parser.parse_args()
    generate(args.directory, args.capacities)
