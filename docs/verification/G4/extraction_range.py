"""Prepare one 6 m/s extraction diagnostic without modifying the original Case."""

import argparse
import hashlib
import json
from pathlib import Path

BASE = (
    "3625b410b9e7a029ad2aa70b02fa3d5db815dfa047a54f9cec90837009503ba2",
    "b690a2e731ee243676be35b14534ff7df2f40aedad1525ce7d9187f31b5742f8",
)


def encode(data):
    return json.dumps(data, separators=(",", ":")).encode()


def prepare(base, destination, trial, layout=None):
    raw = (base / "case.json").read_bytes()
    policy = (base / "source.si").read_bytes()
    if (hashlib.sha256(raw).hexdigest(), hashlib.sha256(policy).hexdigest()) != BASE:
        raise ValueError("expected the reference two-row input")
    case, si = json.loads(raw), json.loads(policy)
    eigen = case["numerics"]["eigen"]
    if trial == "count":
        eigen["nev"] = 4
    elif trial == "space":
        eigen["ncv"] = 24
    elif trial == "seed":
        if layout is None or len(layout) != 64 or len(bytes.fromhex(layout)) != 32:
            raise ValueError("expected SHA-256 of the prepared layout")
        vector = [{"real": int(i == 2), "imaginary": 0} for i in range(908)]
        eigen["seed"] = {"kind": "explicit_layout", "layout": layout, "values": vector}
        quantities = []
        for row in si["quantities"]:
            if row["path"].startswith("/numerics/eigen/seed/value/"):
                part = row["path"].split("/")[-1]
                for i in range(908):
                    quantities.append(dict(row, path=f"/numerics/eigen/seed/values/{i}/{part}"))
            else:
                quantities.append(row)
        si["quantities"] = quantities
    elif trial != "reference":
        raise ValueError("unknown trial")
    raw = encode(case)
    si.update(source_byte_count=len(raw), source_sha256=hashlib.sha256(raw).hexdigest())
    destination.mkdir()
    (destination / "solve-flutter-wide-search.json").write_bytes(raw)
    (destination / "solve-flutter-wide-search.si").write_bytes(encode(si))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("destination", type=Path)
    parser.add_argument("trial", choices=("reference", "count", "space", "seed"))
    parser.add_argument("--layout")
    prepare(**vars(parser.parse_args()))
