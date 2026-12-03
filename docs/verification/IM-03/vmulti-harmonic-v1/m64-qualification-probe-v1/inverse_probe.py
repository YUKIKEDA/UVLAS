"""Measure actual M64 parity-block certificate subproblems without claiming a full inverse."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import verified_inverse_bound as inv
M64_SHA="a81f4d015a11edf76a42805ef04a77b9f692c172a42cfd500608084c4ff6377e"


def main(path):
    start=monotonic()
    inv.binary64_environment()
    with path.open("rb") as f:
        if file_digest(f,"sha256").hexdigest()!=M64_SHA:
            raise ValueError("Wrong M64 archive")
    raw=np.load(path,mmap_mode="r",allow_pickle=False)
    if raw.shape!=(16384,16384) or raw.dtype!=np.complex128:
        raise ValueError("Unexpected matrix dimensions")
    reps=np.asarray([k*128+j for k in range(128) for j in range(64)])
    clocked=[]
    for size in (512,1024):
        base=np.arange(0,len(reps),len(reps)//size)
        # Alternate the span positions in each chordwise block so the test
        # includes the first and final quarter of both wings.
        picked=reps[base+(base//64)%(len(reps)//size)]
        reflected=(picked//128)*128+127-picked%128
        for sign in (1,-1):
            at=monotonic()
            formed,error,skew=inv.split_q48(raw,picked,reflected,sign)
            formed_at=monotonic()
            result,proof=inv.certificate(formed,error)
            if result is None or not arb(proof["original_defect_inf_upper"]).upper()<1:
                raise ValueError("M64 restricted parity block not certified")
            clocked.append(dict(n=size,sign=sign,projection_seconds=formed_at-at,
                                total_seconds=monotonic()-at,**proof))
    # Uniform two-limb cap for WORD_BITS=38 and BASE_BITS=19:
    # high limbs <= 2^19 and their complex-identity sum <= 2^20.
    m=2**19
    cap8192=8192*(m*m+m*m+(2*m)*(2*m))
    cap4096=4096*(m*m+m*m+(2*m)*(2*m))
    if not cap4096<2**53<=cap8192:
        raise ValueError("Unexpected exact-integer splitting requirement")
    print(json.dumps(dict(scope="Principal restrictions only",cases=clocked,
                          maximum_uniform_cap_full_inner_dim=cap8192,
                          maximum_uniform_cap_at_split_dim_4096=cap4096,
                          total_seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    main(p.parse_args().archive)
