"""Restore the coarse ideal operator used in a two-axis harmonic comparison."""

import argparse
import fcntl
import os
import shutil
from pathlib import Path

import age_blocks
import numpy as np
import recover

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[4]
COARSE_SHA = "1559fca27e9f3f3a98f83a7d192cec15bb94444d5bf78c837f05f6e2b732e11d"


def configure(m, n):
    total = 2 * m * n
    recover.M, recover.N = m, n
    recover.COUNT, recover.ROWS = total, total // 2
    recover.BYTES, recover.BLOCK = total * 16, 64
    recover.LEFT = np.flatnonzero(np.arange(total) % n < n // 2)
    recover.MIRROR = np.arange(total).reshape(-1, n)[:, ::-1].ravel()
    recover.TE = np.r_[(m - 1) * n : m * n, (2 * m - 1) * n : total]
    recover.PROBES = np.array([0, n // 2 - 1, m * n - n, m * n, 2 * m * n - n])
    age_blocks.TOTAL = recover.ROWS // age_blocks.GROUP


def matrix(output, blocks, expected):
    setup = recover.context(REPO)
    ticket = output / "ticket.json"
    if not ticket.exists() and any(output.iterdir()):
        raise ValueError("Unowned coefficient data")
    recover.publish(
        ticket,
        dict(
            id=f"V-MULTI-D5-M{recover.M}-N{recover.N}-Q48",
            expected_sha256=expected,
            script_sha256=recover.digest(Path(recover.__file__)),
            driver=recover.digest(Path(__file__)),
            wake_sha256=recover.WAKE,
            numpy=np.__version__,
            block_rows=recover.BLOCK,
        ),
    )
    owner = recover.digest(ticket)
    pending = output / "q-half-48.pending.npy"
    final = output / "q-half-48.npy"
    seal = output / "archive.json"
    if pending.exists() and final.exists():
        raise ValueError("Ambiguous archive")
    if not pending.exists() and not final.exists():
        if seal.exists() or any(output.glob("stored-*.json")):
            raise ValueError("Missing coefficients")
        with pending.open("xb") as stream:
            stream.write(recover.npy_header())
    file = final if final.exists() else pending
    with file.open("rb" if file == final else "r+b") as stream:
        first = recover.inspect_prefix(output, stream, owner)
        if first != recover.ROWS and (file == final or seal.exists()):
            raise ValueError("Truncated sealed coefficient matrix")
        stop = min(first + blocks * recover.BLOCK, recover.ROWS)
        if shutil.disk_usage(output).free < (stop - first) * recover.BYTES + 2**27:
            raise ValueError("Insufficient disk space")
        for begin in range(first, stop, recover.BLOCK):
            raw = recover.assemble(setup, recover.LEFT[begin : begin + recover.BLOCK]).tobytes()
            stream.write(raw)
            stream.flush()
            os.fsync(stream.fileno())
            recover.publish(output / f"stored-{begin:05}.json", recover.receipt(begin, raw, owner))
            print(
                "Stored",
                begin // recover.BLOCK + 1,
                "of",
                recover.ROWS // recover.BLOCK,
                flush=True,
            )
    if stop != recover.ROWS:
        return
    if recover.digest(file) != expected:
        raise ValueError("Different coefficient file")
    raw = np.load(file, mmap_mode="r", allow_pickle=False)
    controls = recover.check_rows(setup, raw[np.searchsorted(recover.LEFT, recover.PROBES)])
    if file != final:
        file.rename(final)
    recover.publish(seal, dict(owner=owner, sha256=expected, controls=controls, complete=True))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dest", type=Path)
    parser.add_argument("--probe", action="store_true")
    parser.add_argument("--blocks", type=int, default=128)
    options = parser.parse_args()
    folder = options.dest.resolve()
    if folder.is_relative_to(REPO) or REPO.is_relative_to(folder) or not 0 <= options.blocks <= 128:
        parser.error("Use a separate coefficient directory and a valid block limit")
    configure(64, 128)
    recover.EXPECTED = COARSE_SHA
    if options.probe:
        setup = recover.context(REPO)
        print(recover.check_rows(setup, recover.assemble(setup, recover.PROBES)))
        return
    folder.mkdir(parents=True, exist_ok=True)
    lock = os.open(folder, os.O_DIRECTORY | os.O_RDONLY)
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        matrix(folder, options.blocks, COARSE_SHA)
    finally:
        os.close(lock)


if __name__ == "__main__":
    main()
