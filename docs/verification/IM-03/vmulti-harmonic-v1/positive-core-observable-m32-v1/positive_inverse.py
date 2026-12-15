"""Certify the positive frozen matrix with its own parity inverse defects."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import m64_split_inverse


def main(root,side):
    started=monotonic()
    parent=json.loads((root/"full-assembly.json").read_bytes())
    digest=parent["raw_sha256"]
    file=root/"positive/q-positive-48.npy"
    with file.open("rb") as fp:
        if file_digest(fp,"sha256").hexdigest()!=digest:
            raise ValueError("Positive core matrix hash mismatch")
    raw=np.load(file,allow_pickle=False,mmap_mode="r")
    if raw.shape!=(8192,8192) or raw.dtype!=np.complex128 or parent["core_m"]!=1e-5:
        raise ValueError("Wrong positive problem dimensions")
    rows=np.array([i for i in range(8192) if i%128<64])
    mirrors=rows//128*128+127-rows%128
    m64_split_inverse.M64_SHA=digest
    result=m64_split_inverse.certify(raw,rows,mirrors,1 if side=="even" else -1)
    result["elapsed_with_archive_seconds"]=monotonic()-started
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("side",choices=("even","odd"))
    a=p.parse_args()
    main(a.root,a.side)
