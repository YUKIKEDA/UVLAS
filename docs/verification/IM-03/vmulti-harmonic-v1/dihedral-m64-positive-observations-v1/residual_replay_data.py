"""Translate the independent first drive and summarize the sampled native residual."""
from argparse import ArgumentParser
import json
import math
from pathlib import Path

import numpy as np


def circulation(source, output):
    with np.load(source,allow_pickle=False) as state:
        values=state["primal"]
    m,n=64,128
    if values.shape!=(m*n,4) or not np.isfinite(values).all():
        raise ValueError("Unexpected independent even circulation roster")
    indices=[]
    for surface in range(4):
        for chord in range(m):
            for j in range(n//2):
                span=j+(surface%2)*(n//2)
                indices.append((surface//2*m+chord)*(n//2)+min(span,n-1-span))
    output.write_bytes(values[np.array(indices),0].astype("<c16").tobytes())


def rectangles(line):
    fields=dict(word.split("=",1) for word in line.split())
    result={}
    for kind in ("static","dynamic","residual"):
        lo,hi,imag_lo,imag_hi=map(float,fields[kind].split(","))
        result[kind]=[
            math.hypot((lo+hi)/2,(imag_lo+imag_hi)/2),
            math.hypot((hi-lo)/2,(imag_hi-imag_lo)/2),
        ]
    return dict(row=int(fields["row"]),face=int(fields["face"]),
                tol=float(fields["tolerance"]),**result)


def summarize(log):
    lines=log.read_text().splitlines()
    if any(line.startswith("row_error=") for line in lines):
        raise ValueError("Representative row action rejected")
    rows=[rectangles(line) for line in lines if line.startswith("row=")]
    if len(rows)!=48 or len({row["face"] for row in rows})!=len(rows):
        raise ValueError("Representative physical faces are missing")
    print(json.dumps(rows,indent=2))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("kind",choices=("circulation","summarize"))
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path,nargs="?")
    a=p.parse_args()
    if a.kind=="circulation":
        circulation(a.input,a.output)
    else:
        summarize(a.input)
