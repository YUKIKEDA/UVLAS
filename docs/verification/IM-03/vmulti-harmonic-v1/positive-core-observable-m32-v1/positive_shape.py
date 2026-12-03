"""Check the archived positive-core static terms across proof batch layouts."""
import argparse
import json
from pathlib import Path

import check_frozen_shape as old


def main(repo,root):
    q=json.loads((root/"full-assembly.json").read_bytes())
    if q["core_m"]!=1e-5 or q["angle"]!=0:
        raise ValueError("Expected the ordinary horizontal positive core")
    original=old.load_inputs
    def positive_source(path):
        ref,frozen=original(path)
        ring=ref.ring_projection
        ref.ring_projection=lambda points,normals,panels,_:ring(points,normals,panels,1e-5)
        return ref,frozen
    old.load_inputs=positive_source
    old.Q48_SHA=q["raw_sha256"]
    old.main(repo,root/"positive/q-positive-48.npy")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    main(a.repo,a.root)
