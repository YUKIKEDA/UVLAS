"""Check the frozen G5 candidate and its measured dictionary sizes."""

import argparse
import csv
import hashlib
import io
import json
import subprocess
from pathlib import Path


def stations(directory: Path) -> bytes:
    digests = json.loads(Path(__file__).with_name("digests.json").read_bytes())
    for name in ("input.json", "patches-01.json"):
        data = (directory / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != digests[name]:
            raise ValueError(f"unexpected candidate data in {name}")
    grid = json.loads((directory / "patches-01.json").read_bytes())
    return "".join(" ".join(map(str, row)) + "\n" for row in grid).encode("ascii")


def run(directory: Path, binary: Path, reuse: bool) -> None:
    records = stations(directory)
    command = [str(binary)]
    if reuse:
        command.append("--reuse-denominator")
    for invalid in (b"", records.replace(b"main 0 16 0 4", b"main 0 16 1 4", 1)):
        bad = subprocess.run(command, input=invalid, capture_output=True, check=False)
        if bad.returncode != 1 or bad.stderr.strip() != b"expected candidate 01":
            raise RuntimeError("candidate rejection failed")
    output = subprocess.check_output(command, input=records)
    rows = list(csv.reader(io.StringIO(output.decode("ascii"))))
    if rows[0] != ["patch", "i", "j", "raw_scalar", "with_anchor_scalar", "local_rank"]:
        raise ValueError("unexpected columns")
    counts = {"main": [451, 451, 418, 451], "tail": [450, 451, 418, 451]}
    for line, row in zip(records.decode().splitlines(), rows[1:], strict=True):
        name, i, _, j, _ = line.split()
        anchors = str(counts[name][int(j)]) if name in counts else "NA"
        rank = "unmeasured" if name in counts else "curved_boundary"
        if (name, i, j) == ("main", "0", "0"):
            rank = "295" if reuse else "RankUnresolved"
        if row != [name, i, j, "246", anchors, rank]:
            raise ValueError(f"reassess candidate 01 at {line}: {row}")
    print(output.decode("ascii"), end="")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--reuse-denominator", action="store_true")
    args = parser.parse_args()
    run(args.directory, args.binary.resolve(), args.reuse_denominator)
