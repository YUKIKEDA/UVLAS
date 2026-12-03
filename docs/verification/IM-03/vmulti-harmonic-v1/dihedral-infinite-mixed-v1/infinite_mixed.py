"""Compare paired semi-infinite triangles and compute the next chord gate."""
import argparse
import json
from pathlib import Path

from flint import arb

import compare_axes as axes
from compare_mixed import mixed,controls
from combine_positive import read
from summary import magnitude

GRIDS=((8,32),(8,64),(16,32),(16,64),(16,128),(32,64),(32,128))


def load(root,m,n):
    data=read(root/f"high-m{m}n{n}.json")
    if (data["case"]!=[5,m,n] or data["integration_order"]!=5 or data["endpoint_terms"]!=4
            or data["signed_rows"]!=2*m*n or data["cutoff_coefficients"]!=4*m*n*n):
        raise ValueError("Incomplete signed semi-infinite grid owner")
    return data["observations"]


def main(root):
    data=[load(root,*k) for k in GRIDS]
    rows=[]
    for a,b,c,d,e,f,g in zip(*data,strict=True):
        owner=("wing_quantity","drive")
        if any(r[k]!=d[k] for r in (a,b,c,e,f,g) for k in owner):
            raise ValueError("The two mixed rectangles changed the observation owner")
        qold,lo1,hi1=mixed((a,b,c,d),False)
        qnew,lo2,hi2=mixed((d,e,f,g),False)
        _,q,_=axes.increment(e,g)
        budget=axes.PHASE_BUDGET
        ceiling=budget/(budget+q)
        # B*d/(B+d) is increasing in both nonnegative arguments. Using
        # endpoints avoids losing sharpness to repeated interval variables.
        p0,p1=q.lower(),q.upper()
        b0,b1=budget.lower(),budget.upper()
        next_limit=axes.interval((b0*p0/(b0+p0)).lower(),(b1*p1/(b1+p1)).upper())
        rows.append(dict(**{k:d[k] for k in owner},coarse=qold,fine=qnew,
                         magnitude_decreased=hi2<lo1,magnitude_increased=lo2>hi1,
                         fine_over_coarse_upper=None if not lo1>0 else str((hi2/lo1).upper()),
                         latest_n128_chord_phase_deg=axes.packed(q),
                         finer_grid_q_ceiling_using_entire_phase_budget=axes.packed(ceiling),
                         next_increment_max_optimistic_deg=axes.packed(next_limit),
                         pair_excludes_common_limit=q.lower()>(2*budget).upper()))
    maximum={}
    for side in ("coarse","fine"):
        r=max(rows,key=lambda v:magnitude(v[side]["relative_percent_of_fine_vertex"]))
        maximum[side]=dict(wing_quantity=r["wing_quantity"],drive=r["drive"],
                           relative_percent_upper=str(magnitude(r[side]["relative_percent_of_fine_vertex"])))
    print(json.dumps(dict(ancestor_rectangle=[[8,32],[8,64],[16,32],[16,64]],
                          fine_rectangle=[[16,64],[16,128],[32,64],[32,128]],observations=rows,
                          maximum_relative_percent=maximum,strict_decreases=sum(r["magnitude_decreased"] for r in rows),
                          strict_increases=sum(r["magnitude_increased"] for r in rows),
                          paired_1p2deg_violations=sum(r["pair_excludes_common_limit"] for r in rows),
                          next_chord_grid=dict(case=[5,64,128],unknowns=16384,
                                               bound_coefficients=16384**2,release_coefficients=16384*256,
                                               dense_np_complex128_bytes=16384**2*16+128),
                          separable_and_orientation_controls=controls()),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    main(p.parse_args().out)
