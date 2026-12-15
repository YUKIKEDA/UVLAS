"""Restore the 5-degree ideal V-MULTI original matrix, one 64-row block at a time."""
import argparse
import fcntl
from hashlib import file_digest, sha256
import importlib.util
import io
import json
import os
from pathlib import Path
import shutil
import tempfile

import numpy as np

M, N = 128, 256
COUNT = 2 * M * N
BLOCK = 64
ROWS = COUNT // 2
BYTES = COUNT * 16
EXPECTED = "48617daeb39145e3cd77a372e225a10cfb24f0d683920af55acac9efe79a98eb"
WAKE = "c1aee157df76b7c5025de13e2ff290611b36051ce3cddc56e3998ffe38ba34bb"
LEFT = np.flatnonzero(np.arange(COUNT) % N < N // 2)
MIRROR = np.arange(COUNT).reshape(-1, N)[:, ::-1].ravel()
PROBES = np.array([0, 27146, 32768])
TE = np.r_[(M-1)*N:M*N, (2*M-1)*N:COUNT]


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def context(repo):
    # The frozen driver verifies its own dependencies, including the ideal fixture.
    path, = [p for p in repo.rglob("dihedral_wake.py") if digest(p) == WAKE]
    spec = importlib.util.spec_from_file_location("dihedral_wake", path)
    wake = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(wake)
    ref, _ = wake.load_driver(repo).load_inputs(repo)
    wings, q, n, _, panels = ref.received_context(5, M, N)
    # age_partition depends only on the global minimum distance. Taking the
    # smallest first interval gives the same rule without a 65536 x 512 tensor.
    ages = min((ref.age_partition(part, wings) for part in np.array_split(q, 64)),
               key=lambda knots: knots[1])
    return ref, wake, wings, q, n, panels, ref.subdivide(ages, 4)


def assemble(ctx, rows):
    ref, wake, wings, q, n, panels, partition = ctx
    values = ref.ring_projection(q[rows], n[rows], panels, 0.).astype("<c16")
    values[:, TE] += wake.reduced_wake(ref)(q[rows], n[rows], wings, 0., partition, 48)
    if values.shape != (len(rows), COUNT) or not np.isfinite(values).all():
        raise ValueError("Invalid formal coefficient block")
    return values


def direct_static(point, normal, panels):
    # Endpoint-vector form of the straight vortex, evaluated independently of
    # the projected-distance formula. Rationalize the antiparallel denominator.
    offset = point.astype(np.longdouble) - panels
    total = np.zeros(len(panels), dtype=np.longdouble)
    for edge in range(4):
        a, b = offset[:, edge], offset[:, (edge + 1) % 4]
        u, v = np.linalg.norm(a, axis=1), np.linalg.norm(b, axis=1)
        cross = np.cross(a, b)
        dot = np.sum(a * b, axis=1)
        denom = u * v + dot
        mask = dot < 0
        denom[mask] = np.sum(cross[mask] ** 2, axis=1) / (u * v - dot)[mask]
        total += np.sum(cross * normal, axis=1) * (u + v) / (u * v * denom)
    return total / (4 * np.arccos(np.longdouble(-1)))


def check_rows(ctx, stored):
    ref, wake, wings, q, n, panels, partition = ctx
    ids = np.r_[PROBES, MIRROR[PROBES]]
    observed = np.vstack((stored, stored[:, MIRROR]))
    target = np.array([direct_static(q[i], n[i], panels) for i in ids], dtype=np.clongdouble)
    direct = ref.additive_wake(q[ids], n[ids], wings, 0., partition, 48)
    target[:, TE] += direct
    wrong = wake.reduced_wake(ref, reverse_terminal=True)(q[ids], n[ids], wings, 0., partition, 48)
    scale = np.linalg.norm(target, axis=1)
    error = np.linalg.norm(target - observed, axis=1) / scale
    mutation = np.linalg.norm(wrong - direct, axis=1) / scale
    if not np.all(error < 1e-9) or not np.all(mutation > 1e-10):
        raise ValueError(f"Independent control failed: {error}, {mutation}")
    return dict(receivers=ids.tolist(), columns=COUNT, max_relative_l2=float(error.max()),
                reversed_terminal_min=float(mutation.min()),
                representative_words_sha256=sha256(stored.tobytes()).hexdigest())


def npy_header():
    stream = io.BytesIO()
    np.lib.format.write_array_header_1_0(
        stream, dict(descr="<c16", fortran_order=False, shape=(ROWS, COUNT)))
    return stream.getvalue()


def publish(path, record):
    # The lock serializes writers. Completion records must never overwrite evidence.
    data = json.dumps(record, sort_keys=True, allow_nan=False).encode() + b"\n"
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"Conflicting receipt: {path.name}")
        return
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        tmp = Path(temp.name)
        try:
            temp.write(data)
            temp.flush()
            os.fsync(temp.fileno())
        except BaseException:
            tmp.unlink(missing_ok=True)
            raise
    try:
        os.link(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)


def receipt(begin, data, owner):
    if len(data) != BLOCK * BYTES:
        raise ValueError("Short coefficient block")
    return dict(begin=begin, count=BLOCK, owner=owner, sha256=sha256(data).hexdigest())


def inspect_prefix(out, stream, owner):
    header = npy_header()
    if stream.read(len(header)) != header:
        raise ValueError("Changed matrix layout")
    records = set(out.glob("stored-*.json"))
    begin = 0
    while begin < ROWS:
        path = out / f"stored-{begin:05}.json"
        if path not in records:
            break
        records.remove(path)
        if json.loads(path.read_bytes()) != receipt(begin, stream.read(BLOCK * BYTES), owner):
            raise ValueError(f"Receipt mismatch at representative {begin}")
        begin += BLOCK
    if records or len(stream.read(BLOCK * BYTES + 1)) > (BLOCK * BYTES if begin < ROWS else 0):
        raise ValueError("Noncontiguous archive")
    stream.seek(len(header) + begin * BYTES)
    return begin


def campaign(ctx, out, limit, verify):
    ticket = out / "ticket.json"
    pending = out / "q-half-48.pending.npy"
    final = out / "q-half-48.npy"
    complete = out / "archive.json"
    identity = dict(id="V-MULTI-D5-M128-N256-Q48", expected_sha256=EXPECTED,
                    script_sha256=digest(Path(__file__)), wake_sha256=WAKE,
                    numpy=np.__version__, block_rows=BLOCK)
    if not ticket.exists():
        if verify or any(out.iterdir()):
            raise ValueError("Missing owner or nonempty destination")
        publish(ticket, identity)
    if json.loads(ticket.read_bytes()) != identity:
        raise ValueError("Different archive owner")
    owner = digest(ticket)
    if final.exists() and pending.exists():
        raise ValueError("Ambiguous matrix state")
    if not final.exists() and not pending.exists():
        if verify or complete.exists() or any(out.glob("stored-*.json")):
            raise ValueError("Missing matrix")
        with pending.open("xb") as stream:
            stream.write(npy_header())
    file = final if final.exists() else pending
    with file.open("rb" if verify or file == final else "r+b") as stream:
        start = inspect_prefix(out, stream, owner)
        if start != ROWS and (verify or file == final or complete.exists()):
            raise ValueError("Full verification requires all 512 blocks")
        stop = min(start + limit * BLOCK, ROWS)
        if (stop - start) * BYTES + 2**27 > shutil.disk_usage(out).free:
            raise ValueError("Insufficient storage for requested run")
        for begin in range(start, stop, BLOCK):
            values = assemble(ctx, LEFT[begin:begin + BLOCK])
            data = values.tobytes()
            stream.write(data)
            stream.flush()
            os.fsync(stream.fileno())
            publish(out / f"stored-{begin:05}.json", receipt(begin, data, owner))
            print(f"Committed {begin // BLOCK + 1}/{ROWS // BLOCK}", flush=True)
    if stop != ROWS:
        return dict(complete=False, resumed_at=start, stored_rows=stop)
    actual = digest(file)
    if actual != EXPECTED:
        raise ValueError(f"Formal NPY mismatch: {actual}")
    matrix = np.load(file, allow_pickle=False, mmap_mode="r")
    checks = check_rows(ctx, matrix[np.searchsorted(LEFT, PROBES)])
    result = dict(complete=True, owner=owner, sha256=actual, controls=checks)
    if verify:
        if file != final or json.loads(complete.read_bytes()) != result:
            raise ValueError("Missing or inconsistent final evidence")
    else:
        if file == pending:
            pending.rename(final)
        publish(complete, result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("repo", type=Path)
    parser.add_argument("mode", choices=("probe", "run", "verify"))
    parser.add_argument("--out", type=Path)
    parser.add_argument("--blocks", type=int, default=1)
    args = parser.parse_args()
    root = args.repo.resolve()
    if not 1 <= args.blocks <= ROWS // BLOCK:
        parser.error("Expected between 1 and 512 new blocks")
    if args.mode == "probe":
        ctx = context(root)
        report = check_rows(ctx, assemble(ctx, PROBES))
    else:
        if args.out is None or args.out.resolve().is_relative_to(root):
            parser.error("Supply a separate destination outside the checkout")
        out = args.out.resolve()
        if args.mode == "run":
            out.mkdir(parents=True, exist_ok=True)
        lock = os.open(out, os.O_RDONLY | os.O_DIRECTORY)
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            report = campaign(context(root), out, args.blocks, args.mode == "verify")
        finally:
            os.close(lock)
    print(json.dumps(report, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
