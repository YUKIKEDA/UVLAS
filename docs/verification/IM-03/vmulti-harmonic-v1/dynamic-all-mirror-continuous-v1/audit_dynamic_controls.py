"""Independent continuous mirror checks at full-sweep controlling rows."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

from flint import acb, arb
import numpy as np

import certify_phase as phase
import horizontal_wake
from roundoff_bridge import Q48_SHA

M,N=32,128


def mirror(i):
    return i//N*N+N-1-i%N


def complex_binary(value):
    return acb(arb(float(value.real)),arb(float(value.imag)))


def static_row_from_archive_layout(ref,query,normals,panels,row):
    start=(row//64)*64
    rows=slice(start,start+64)
    static=ref.ring_projection(query[rows],normals[rows],panels,0)
    return static[row-start]


def main(repo,archive,full,independent):
    with archive.open("rb") as raw:
        if file_digest(raw,"sha256").hexdigest()!=Q48_SHA:
            raise ValueError("Different archived matrix")
    matrix=np.load(archive,allow_pickle=False,mmap_mode="r")
    _,_,strips,points=phase.geometry(M,N)
    ref,_=horizontal_wake.load_inputs(repo)
    _,q,n,_,panels=ref.received_context(0,M,N)
    records=json.loads((full/"numeric.json").read_bytes())
    summary=json.loads((full/"summary.json").read_bytes())
    account=json.loads(independent.read_bytes())
    by_row={ij:r["dynamic_plus_addition_l1_upper"][side]
            for r in records for side,ij in enumerate((r["row"],r["mirror"]))}
    decisive=[r[0] for r in summary["max_dynamic_plus_addition_l1_upper"]]
    decisive.extend((account["largest_combined_row"][0],8064,6079))
    representatives=sorted({min(i,mirror(i)) for i in decisive})
    checks=[]
    for i in representatives:
        opposite=mirror(i)
        first=static_row_from_archive_layout(ref,q,n,panels,i)
        second=static_row_from_archive_layout(ref,q,n,panels,opposite)
        near=(i//(M*N))*N+i%N
        far=(1-i//(M*N))*N+i%N
        for index in (near,far):
            orig,a,b=strips[index]
            mirrored,c,d=strips[mirror(index)]
            w=phase.age_coefficient(points[i],a,b,eval_limit=90000)
            opposite_w=phase.age_coefficient(points[opposite],c,d,eval_limit=90000)
            if not (w-opposite_w).contains(0):
                raise ValueError("Independent continuous dynamic mirror check differs")
            values=[]
            for r,col,exact,static in [(i,orig,w,first),(opposite,mirrored,opposite_w,second)]:
                combined_frozen=complex_binary(matrix[r,col])-arb(float(static[col]))
                difference=abs(exact-combined_frozen)
                if not difference.upper()<=arb(by_row[r]).upper():
                    raise ValueError("Independent continuous residual exceeded the full row bound")
                values.append(dict(row=r,column=col,exact_dynamic_plus_add_l1_upper=str(difference.upper())))
            checks.append(values)
    if not checks:
        raise ValueError("No controls checked")
    print(json.dumps(dict(representative_controls=representatives,mirror_pairs=checks,
                          evaluated_coefficients=2*len(checks)),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("full",type=Path)
    p.add_argument("independent",type=Path)
    a=p.parse_args()
    main(a.repo,a.archive,a.full,a.independent)
