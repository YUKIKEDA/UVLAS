"""Relate both static batch shapes at each TE coefficient of the archive."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import file_digest, sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

import numpy as np

from horizontal_wake import load_inputs
from roundoff_bridge import Q48_SHA
from static_sweep import BATCH, M, N, mirror

CONTEXT=None
ARCHIVE_BLOCK=64


def chord_line(k):
    ref,points,normals,panels,release=CONTEXT
    lo=k*N
    ideal_archive_layout=[]
    for base in range(lo,lo+N,ARCHIVE_BLOCK):
        s=slice(base,base+ARCHIVE_BLOCK)
        values=ref.ring_projection(points[s],normals[s],panels,0)
        ideal_archive_layout.append(values[:,release])
    archive_order=np.concatenate(ideal_archive_layout)
    verification_order=np.empty_like(archive_order)
    for base in range(lo,lo+N//2,BATCH):
        regular=list(range(base,base+BATCH))
        ids=np.asarray(regular+[mirror(j) for j in regular])
        values=ref.ring_projection(points[ids],normals[ids],panels,0)
        verification_order[ids-lo]=values[:,release]
    if not np.array_equal(archive_order.view(np.uint64),verification_order.view(np.uint64)):
        raise ValueError(f"Different frozen static TE under batch layouts at chord block {k}")
    return sha256(archive_order.astype("<f8",copy=False).tobytes()).digest()


def main(repo,archive):
    global CONTEXT
    start=monotonic()
    with archive.open("rb") as source:
        if file_digest(source,"sha256").hexdigest()!=Q48_SHA:
            raise ValueError("Different frozen archive")
    ref,_=load_inputs(repo)
    _,p,n,_,faces=ref.received_context(0,M,N)
    release=np.r_[(M-1)*N:M*N,(2*M-1)*N:2*M*N]
    CONTEXT=(ref,p,n,faces,release)
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as workers:
        hashes=list(workers.map(chord_line,range(2*M)))
    print(json.dumps(dict(archive_preassembly_block=ARCHIVE_BLOCK, static_proof_batch=BATCH*2,
                          exact_te_frozen_bits_compared=2*M*N*len(release),
                          sorted_chord_receipts_sha256=sha256(b"".join(hashes)).hexdigest(),
                          elapsed_seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    args=p.parse_args()
    main(args.repo,args.archive)
