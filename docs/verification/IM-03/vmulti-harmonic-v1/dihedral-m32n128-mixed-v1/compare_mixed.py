"""Compare the nested rectangles using four independently qualified vertices."""
import argparse
import json
from pathlib import Path

from flint import acb,arb

import compare_axes as axes
from combine_positive import read
from positive_observations import rz
from summary import magnitude

GRIDS=((8,32),(8,64),(16,32),(16,64),(16,128),(32,64),(32,128))


def rectangle(x,y,z,t):
    return t-y-z+x


def nonnegative(x):
    return dict(lower=str(max(arb(0),x.lower())),upper=str(x.upper()))


def mixed(rows,cutoff):
    v=[axes.center_and_radius(f,cutoff) for f in rows]
    c=rectangle(*(p for p,_ in v))
    e=sum(r for _,r in v).upper()
    a=abs(c)
    lo=max(arb(0),(a.lower()-e).lower())
    hi=(a.upper()+e).upper()
    hull=axes.interval(lo,hi)
    relative=100*hull/axes.amplitude(*v[-1])
    return dict(center=rz(c),uncertainty_radius=str(e),absolute_complex_si=nonnegative(hull),
                relative_percent_of_fine_vertex=nonnegative(relative)),lo,hi


def controls():
    # An exactly separable table has zero mixed term even when both axes vary.
    a,b,c,d=map(acb,(7,11,14,18))
    if not rectangle(a,b,c,d).is_zero() or (d+b-c+a).contains(0):
        raise ValueError("Separability control did not reject a changed owner sign")
    return dict(separable_exact_zero=True,misoriented_corner_rejected=True)


def main(repo,run):
    side=repo/axes.BASE/"dihedral-fine-axes-v1"
    old_axis={(m,n):read(side/f"observable-m{m}n{n}.json")
              for m,n in GRIDS if (m,n) not in ((16,64),(32,128))}
    data={**old_axis,(16,64):axes.central(repo),(32,128):read(run/"observable.json")}
    cases=[data[key] for key in GRIDS]
    if any(v["case"]!=[5,*key] or len(v["observations"])!=16 for key,v in zip(GRIDS,cases,strict=True)):
        raise ValueError("The mixed rectangle changed a frozen angle or axis")
    result=[]
    for a,b,c,d,e,f,g in zip(*(v["observations"] for v in cases),strict=True):
        fields=("wing_quantity","drive")
        if any(x[k]!=d[k] for x in (a,b,c,e,f,g) for k in fields):
            raise ValueError("Mixed rectangle changed observation ownership")
        row={k:d[k] for k in fields}
        for desc,with_tail in (("128m",False),("semi_infinite",True)):
            old,lo1,hi1=mixed((a,b,c,d),with_tail)
            new,lo2,hi2=mixed((d,e,f,g),with_tail)
            row[desc]=dict(coarse=old,fine=new,
                           magnitude_decreased=hi2<lo1,magnitude_increased=lo2>hi1,
                           upper_fine_over_coarse=None if not lo1>0 else str((hi2/lo1).upper()))
        row["fine_band_chord_delta_128m"]=axes.increment(e,g)[0]
        row["fine_band_span_delta_128m"]=axes.increment(f,g)[0]
        result.append(row)
    maxima={}
    for s in ("128m","semi_infinite"):
        stats={}
        for key in ("coarse","fine"):
            chosen=max(result,key=lambda row:magnitude(row[s][key]["relative_percent_of_fine_vertex"]))
            stats[key]=dict(wing_quantity=chosen["wing_quantity"],drive=chosen["drive"],
                              relative_percent_upper=str(magnitude(chosen[s][key]["relative_percent_of_fine_vertex"])))
        stats["decreased_count"]=sum(r[s]["magnitude_decreased"] for r in result)
        stats["increased_count"]=sum(r[s]["magnitude_increased"] for r in result)
        maxima[s]=stats
    print(json.dumps(dict(old_rectangle=((8,32),(8,64),(16,32),(16,64)),
                          new_rectangle=((16,64),(16,128),(32,64),(32,128)),
                          frozen_control=controls(),observations=result,maxima=maxima),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("mixed_output",type=Path)
    a=p.parse_args()
    main(a.repo,a.mixed_output)
