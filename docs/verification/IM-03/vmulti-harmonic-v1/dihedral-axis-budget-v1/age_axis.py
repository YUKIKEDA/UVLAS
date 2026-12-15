"""Certify all coarse rows, including committed blocks of a growing archive."""

import argparse
import fcntl
import json
import os
import time
from pathlib import Path

import age_blocks
import coefficients
import recover


def certify(root, workers, timeout):
    matrix = root / "matrix"
    out = root / "age"
    out.mkdir(exist_ok=True)
    lock = os.open(out, os.O_DIRECTORY | os.O_RDONLY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        ticket = json.loads((matrix / "ticket.json").read_bytes())
        if (
            ticket["driver"] != recover.digest(Path(coefficients.__file__))
            or ticket["id"] != f"V-MULTI-D5-M{recover.M}-N{recover.N}-Q48"
        ):
            raise ValueError("Changed matrix driver or grid")
        last = 0
        limit = time.monotonic() + timeout
        while True:
            size = len(list(matrix.glob("stored-*.json")))
            sealed = (matrix / "archive.json").exists()
            if sealed or size > last:
                try:
                    stream = (matrix / "q-half-48.pending.npy").open("rb")
                except FileNotFoundError:
                    stream = (matrix / "q-half-48.npy").open("rb")
                with stream:
                    # Keep the final group pending until the entire file is authenticated.
                    count = (
                        age_blocks.TOTAL
                        if sealed
                        else age_blocks.TOTAL - 1 - len(list(out.glob("group-*.json")))
                    )
                    age_blocks.certify(coefficients.REPO, matrix, out, stream, count, workers)
                if sealed:
                    if not (out / "summary.json").is_file():
                        raise ValueError("Incomplete age enclosure")
                    return
                last = size
                limit = time.monotonic() + timeout
            if time.monotonic() > limit:
                raise TimeoutError("No new matrix receipt")
            time.sleep(3)
    finally:
        os.close(lock)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    args = p.parse_args()
    root = args.root.resolve()
    if root.is_relative_to(coefficients.REPO) or coefficients.REPO.is_relative_to(root):
        p.error("Use a separate output root")
    coefficients.configure(64, 128)
    recover.EXPECTED = coefficients.COARSE_SHA
    certify(root, 2, 1800)


if __name__ == "__main__":
    main()
