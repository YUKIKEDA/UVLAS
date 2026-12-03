"""Count separated N128 row/strip groups and check four fixed-rule sample groups."""
import json
from pathlib import Path
import sys
from time import monotonic

from flint import arb

import certify_phase as phase
from group_age_bound import box,interval_gap,at_center


M,N=32,128
CB,SB=4,16


def receiver_groups(points):
    out={}
    for w in (0,1):
        for c in range(0,M,CB):
            for s in range(0,N,SB):
                represented=[points[(w*M+j)*N+k] for j in range(c,c+CB) for k in range(s,s+SB)]
                out[w,c//CB,s//SB]=box(represented)
    return out


def release_groups(segments):
    data={}
    for w in (0,1):
        for j in range(0,N,SB):
            strips=[(a,b) for _,a,b in segments[w*N+j:w*N+j+SB]]
            length=max(phase.dot(phase.sub(b,a),phase.sub(b,a)).sqrt().upper() for a,b in strips)
            data[w,j//SB]=box([node for strip in strips for node in strip]),length
    return data


def combine(r,s):
    s,length=s
    yz=(interval_gap(r,s,1)**2+interval_gap(r,s,2)**2).sqrt().lower()
    lead=(s.lower[0]-r.upper[0]).lower()
    return r,s,yz,lead,length


def group_fixed_rule(data,ages,factor_roots=False):
    maximum=arb(0)
    debits=[]
    for a,b in zip(ages[:-1],ages[1:],strict=True):
        center=(a+b)/2
        h=(b-a)/2
        geom=at_center(data,center,factor_roots=factor_roots)
        if geom is None:
            continue
        _,radius,bound=geom
        ratio=(h/radius).upper()
        maximum=max(maximum,ratio)
        if ratio<1:
            debits.append((4*h*bound*ratio**96/(1-ratio)).upper())
    count=len(ages)-1
    record=dict(fixed_math_Gauss48_panels=count,certified_panels=len(debits),max_finite_ratio_upper=str(maximum))
    if len(debits)==count:
        record['global_truncation_only_upper']=str(sum(debits).upper())
    return record


def main(repo):
    start=monotonic()
    _,_,segments,points=phase.geometry(M,N)
    receivers=receiver_groups(points)
    releases=release_groups(segments)
    eligible=0
    cross=0
    for r_key,rcvr in receivers.items():
        for s_key,src in releases.items():
            d=combine(rcvr,src)
            if d[2]>0 or d[3]>0:
                eligible+=1
            if r_key[0]!=s_key[0]:
                cross+=1
                if not d[2]>0:
                    raise ValueError('Different wing z separation lost')
    import horizontal_wake
    ref,_=horizontal_wake.load_inputs(repo)
    rosters,old_points,_,_,_=ref.received_context(0,M,N)
    ages=[arb(float(v)) for v in ref.subdivide(ref.age_partition(old_points,rosters),4)]
    ages[-1]=phase.TERMINAL
    if not all(a<b for a,b in zip(ages[:-1],ages[1:],strict=True)):
        raise ValueError('Invalid independent real age partition')
    selected=[
        ((0,7,2),(1,2)),  # Selected main receiver block, cross-wing release
        ((1,7,2),(0,2)),  # Selected tail receiver block, cross-wing release
        ((1,7,2),(1,7)),  # Same-wing but span-separated
        ((1,7,2),(1,2)),  # Same-wing overlapping boxes
    ]
    samples=[]
    for r,s in selected:
        d=combine(receivers[r],releases[s])
        samples.append(dict(receiver_group=r,source_group=s,transverse_lower=str(d[2]),initial_lead_lower=str(d[3]),
                            principal_half_plane=group_fixed_rule(d,ages),
                            factored_quadratic_roots=group_fixed_rule(d,ages,factor_roots=True)))
    print(json.dumps(dict(grid=[0,M,N],receiver_groups=len(receivers),source_groups=len(releases),
                          combinations=len(receivers)*len(releases),entries_per_combination=CB*SB*SB,
                          separated_for_all_real_ages_groups=eligible,
                          separated_for_all_real_ages_pairs=eligible*CB*SB*SB,
                          cross_wing_groups=cross,sampled_partition_groups=samples,
                          scope='Geometry and the mathematical Gauss rule only; no large coefficient evaluations or archive rounding bridge.',
                          elapsed_seconds=monotonic()-start),indent=2))


if __name__=='__main__':
    main(Path(sys.argv[1]))
