"""Check the first two resumed blocks using direct reads and the frozen assembler."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import tempfile

import numpy as np

import assemble_positive as legacy
import recover

EXPECTED_BLOCKS = [
    "9c7071ccbacf959fc0541b5102cc5844dd3ccd4c0e3c210af4addc15137d4017",
    "472c17bb8de8bef3754d3149c3a95c439187c60b52e608353b71dfd2bf922ecf",
]


def rejected(action, reason):
    try:
        action()
    except ValueError as error:
        if reason not in str(error):
            raise
        return
    raise ValueError(f"Accepted control: {reason}")


def main(repo, out):
    path = out / "q-half-48.pending.npy"
    with path.open("rb") as stream:
        if np.lib.format.read_magic(stream) != (1, 0):
            raise ValueError("Unexpected NPY version")
        layout = np.lib.format.read_array_header_1_0(stream)
        if layout != ((32768, 65536), False, np.dtype("<c16")):
            raise ValueError("Unexpected representative layout")
        offset = stream.tell()
        for block, expected in enumerate(EXPECTED_BLOCKS):
            data = stream.read(64 * 65536 * 16)
            if sha256(data).hexdigest() != expected:
                raise ValueError(f"Different restored block {block}")
    legacy.M, legacy.N, legacy.SIZE, legacy.CORE = 128, 256, 65536, 0.
    legacy.prepare(repo, 5)
    rows = np.array([0, 63, 64, 127])
    original, _, _ = legacy.form(rows)
    sample = np.memmap(path, mode="r", dtype="<c16", offset=offset, shape=(128, 65536))
    if sample[rows].tobytes() != original.tobytes():
        raise ValueError("Frozen assembly differs at a block boundary")
    with tempfile.TemporaryDirectory() as temp:
        copy = Path(temp)
        for name in ("ticket.json", "stored-00000.json", "stored-00064.json"):
            (copy / name).write_bytes((out / name).read_bytes())
        replica = copy / path.name
        with path.open("rb") as stream:
            replica.write_bytes(stream.read(offset + 128 * 65536 * 16))
        def audit():
            recover.campaign(None, copy, 1, True)
        rejected(audit, "requires all 512 blocks")
        with replica.open("r+b") as stream:
            stream.seek(offset)
            byte = stream.read(1)
            stream.seek(offset)
            stream.write(bytes([byte[0] ^ 1]))
        rejected(audit, "Receipt mismatch")
        (copy / "stored-00000.json").unlink()
        rejected(audit, "Noncontiguous archive")
        ticket = copy / "ticket.json"
        record = json.loads(ticket.read_bytes())
        record["id"] = "different-owner"
        ticket.write_text(json.dumps(record))
        rejected(audit, "Different archive owner")
    print("Verified 128 x 65536 words, four complete legacy rows and four rejection controls.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    main(args.repo, args.out)
