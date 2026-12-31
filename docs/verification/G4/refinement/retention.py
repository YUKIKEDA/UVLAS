"""Pin the three wake durations at a common 0.25 s step for G4 diagnostics."""

import argparse
import hashlib
import json
from pathlib import Path

from check_refinement import RETENTION_HASHES
from inputs import encode

def write_cases(base, root):
    raw = (base / "case.json").read_bytes()
    source = (base / "source.si").read_bytes()
    if (hashlib.sha256(raw).hexdigest(), hashlib.sha256(source).hexdigest()) != RETENTION_HASHES[0]:
        raise ValueError("expected the locked two-row input")
    model, si = json.loads(raw), json.loads(source)
    root.mkdir()
    for rows, duration in enumerate((0.5, 0.75, 1), 2):
        model["analysis"]["wake"]["retention"]["duration"] = duration
        case = encode(model)
        digest = hashlib.sha256(case).hexdigest()
        si.update(source_byte_count=len(case), source_sha256=digest)
        data = encode(si)
        if (digest, hashlib.sha256(data).hexdigest()) != RETENTION_HASHES[rows - 2]:
            raise ValueError(f"unexpected input for {rows} rows")
        dest = root / str(rows)
        dest.mkdir()
        (dest / "case.json").write_bytes(case)
        (dest / "source.si").write_bytes(data)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("root", type=Path)
    args = parser.parse_args()
    write_cases(args.base, args.root)
