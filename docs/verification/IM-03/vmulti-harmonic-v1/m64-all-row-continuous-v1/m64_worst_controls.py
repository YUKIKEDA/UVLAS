"""Independent M64 continuous checks at the maximum combined row."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

from flint import acb,arb
import numpy as np

import certify_phase as phase
import horizontal_wake
from inverse_probe import M64_SHA


def main(repo,archive,operator):
    summary=json.loads((operator/"summary.json").read_bytes())
    with archive.open("rb") as f:
        if file_digest(f,"sha256").hexdigest()!=M64_SHA:
            raise ValueError("Wrong M64 archive")
    raw=np.load(archive,mmap_mode="r",allow_pickle=False)
    _,_,strips,q=phase.geometry(64,128)
    ref,_=horizontal_wake.load_inputs(repo)
    _,actual,normals,_,panels=ref.received_context(0,64,128)
    records=[]
    for i in sorted({summary[k][0] for k in ("static_max","dynamic_max","combined_max")}):
        count=16384
        if not 0<=i<count:
            raise ValueError("Wrong M64 max-row id")
        mirror=i//128*128+127-i%128
        statics=[]
        for row in (i,mirror):
            lo=row//64*64
            block=slice(lo,lo+64)
            static=ref.ring_projection(actual[block],normals[block],panels,0)[row-lo]
            statics.append(static)
        for wing in (0,1):
            j=wing*128+i%128
            mate=j//128*128+127-j%128
            col,a,b=strips[j]
            opp,c,d=strips[mate]
            x=phase.age_coefficient(q[i],a,b,eval_limit=90_000)
            y=phase.age_coefficient(q[mirror],c,d,eval_limit=90_000)
            if not (x-y).contains(0):
                raise ValueError("Independent M64 age reflection mismatch")
            for r,s,t,v in ((i,col,x,statics[0]),(mirror,opp,y,statics[1])):
                frozen=raw[r,s]
                saved_plus=acb(arb(float(frozen.real))-arb(float(v[s])),arb(float(frozen.imag)))
                delta=abs(t-saved_plus).upper()
                if not delta<arb(summary["dynamic_max"][1]).upper():
                    raise ValueError("Independent residual exceeds all-row M64 dynamic upper")
                records.append(dict(row=r,column=s,dynamic_and_addition_upper=str(delta)))
    print(json.dumps(dict(worst_row_direct_checks=records),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("operator",type=Path)
    args=p.parse_args()
    main(args.repo,args.archive,args.operator)
