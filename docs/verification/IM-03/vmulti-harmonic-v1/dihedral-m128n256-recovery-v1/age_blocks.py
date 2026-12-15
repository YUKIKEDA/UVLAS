"""Certify only committed representative groups. Require the full NPY seal for completion."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import fcntl
from hashlib import sha256
import json
import multiprocessing
import os
from pathlib import Path

from flint import arb
import numpy as np

import age_proof
import recover

GROUP = 16
TOTAL = recover.ROWS // GROUP


def fingerprint(obj):
    return sha256(json.dumps(obj, sort_keys=True, allow_nan=False).encode()).hexdigest()


class View:
    def __init__(self, stream):
        self.fd = stream.fileno()
        self.offset = len(recover.npy_header())

    def __getitem__(self, ids):
        left = ids[::2]
        begin = int(np.searchsorted(recover.LEFT, left[0]))
        if (len(ids) != 2 * GROUP or begin % GROUP
                or not np.array_equal(left, recover.LEFT[begin:begin + GROUP])
                or not np.array_equal(ids[1::2], recover.MIRROR[left])):
            raise ValueError("Invalid original receiver group")
        data = os.pread(self.fd, GROUP * recover.BYTES, self.offset + begin * recover.BYTES)
        raw = np.frombuffer(data, dtype="<c16").reshape(GROUP, recover.COUNT)
        return np.stack((raw, raw[:, recover.MIRROR]), axis=1).reshape(len(ids), recover.COUNT)


def ids_for(group):
    return recover.LEFT[group*GROUP:(group+1)*GROUP].tolist()


def work(group):
    records = age_proof.proof.worker(ids_for(group))
    for row in records:
        row["fallback"] = age_proof.diagnostics.pop(row["row"])
        row["l1_upper"] = age_proof.row_bounds(row)
        row["continuous_controls"] = {str(k): v for k, v in row["continuous_controls"].items()}
    return records


def validate(records, group):
    if [row["row"] for row in records] != ids_for(group):
        raise ValueError("Different or missing original receiver")
    for row in records:
        if row["l1_upper"] != age_proof.row_bounds(row):
            raise ValueError("Row upper bound mismatch")


def prefix(matrix, stream, owner):
    if stream.read(len(recover.npy_header())) != recover.npy_header():
        raise ValueError("Changed matrix header")
    hashes = []
    for first in range(0, recover.ROWS, recover.BLOCK):
        path = matrix / f"stored-{first:05}.json"
        if not path.exists():
            break
        block = stream.read(recover.BLOCK * recover.BYTES)
        receipt = recover.receipt(first, block, owner)
        if receipt != json.loads(path.read_bytes()):
            raise ValueError("Coefficient receipt mismatch")
        hashes.extend([receipt["sha256"]] * (recover.BLOCK // GROUP))
    return hashes


def certify(repo, matrix, out, stream, limit, workers):
    ticket = matrix / "ticket.json"
    source = json.loads(ticket.read_bytes())
    if (source["expected_sha256"] != recover.EXPECTED
            or source["script_sha256"] != recover.digest(Path(recover.__file__))
            or source["wake_sha256"] != recover.WAKE or source["numpy"] != np.__version__):
        raise ValueError("Changed coefficient generator")
    owner = recover.digest(ticket)
    hashes = prefix(matrix, stream, owner)
    if not hashes:
        raise ValueError("No committed coefficient blocks")
    identity = dict(matrix_owner=owner, runner=recover.digest(Path(__file__)),
                    proof=recover.digest(Path(age_proof.__file__)), group=GROUP,
                    target="3e-8", row_cap="1e-5")
    recover.publish(out / "owner.json", identity)
    jobs = []
    max_bound = arb(0)
    done = 0
    for group, block in enumerate(hashes):
        path = out / f"group-{group:04}.json"
        if not path.exists():
            if len(jobs) < limit:
                jobs.append(group)
            continue
        record = json.loads(path.read_bytes())
        data = record["rows"]
        if (record["owner"] != fingerprint(identity) or record["block"] != block
                or record["digest"] != fingerprint(data)):
            raise ValueError("Proof receipt mismatch")
        validate(data, group)
        max_bound = max(max_bound, *(arb(x).upper() for row in data for x in row["l1_upper"]))
        done += 1
    if done != len(list(out.glob("group-*.json"))):
        raise ValueError("Proof outside the committed matrix prefix")
    if jobs:
        age_proof.prepare(repo, View(stream))
        with ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context("fork")) as pool:
            for group, rows in zip(jobs, pool.map(work, jobs), strict=True):
                validate(rows, group)
                max_bound = max(max_bound, *(arb(x).upper() for row in rows for x in row["l1_upper"]))
                evidence = dict(owner=fingerprint(identity), block=hashes[group],
                                digest=fingerprint(rows), rows=rows)
                recover.publish(out / f"group-{group:04}.json", evidence)
                done += 1
                print(f"Proved {done}/{TOTAL}", flush=True)
    result = dict(verified_rows=done * GROUP * 2, owner=fingerprint(identity),
                  l1_upper=str(max_bound), complete=False)
    if done == TOTAL:
        archive = matrix / "q-half-48.npy"
        if (not archive.samefile(stream.name) or recover.digest(archive) != recover.EXPECTED
                or json.loads((matrix / "archive.json").read_bytes())["sha256"] != recover.EXPECTED):
            raise ValueError("Missing full matrix seal")
        result.update(complete=True, archive_sha256=recover.EXPECTED)
        recover.publish(out / "summary.json", result)
    print(json.dumps(result, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("matrix", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--groups", type=int, default=1)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    root, matrix, out = (p.resolve() for p in (args.repo, args.matrix, args.out))
    if out.is_relative_to(root) or out.is_relative_to(matrix) or matrix.is_relative_to(out):
        parser.error("Use a separate proof destination outside the checkout and matrix")
    if not 0 <= args.groups <= TOTAL or not 1 <= args.workers <= 4:
        parser.error("Expected 0..2048 new groups and 1..4 workers")
    out.mkdir(parents=True, exist_ok=True)
    lock = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        file = matrix / "q-half-48.npy"
        if not file.exists():
            file = matrix / "q-half-48.pending.npy"
        with file.open("rb") as stream:
            certify(root, matrix, out, stream, args.groups, args.workers)
    finally:
        os.close(lock)


if __name__ == "__main__":
    main()
