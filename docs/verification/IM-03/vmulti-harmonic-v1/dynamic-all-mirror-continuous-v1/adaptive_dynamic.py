"""Pilot: proof-controlled sparse age quadrature and archived dynamic residual."""
import argparse
from collections import Counter
from functools import lru_cache
from hashlib import file_digest, sha256
import json
from pathlib import Path
import sys
from time import monotonic

from flint import acb, arb
import numpy as np

from batch_bridge import Interval, coefficient_sum
import certify_phase as phase
from eight_bridge import cross_wing_kernels
from group_age_bound import group_data, independent_age_part, moving
import horizontal_wake
from individual_root_probe import closest_longitudinal, closest_moving_release
from roundoff_bridge import Q48_SHA

M, N = 32, 128
BASE = Path("docs/verification/IM-03/vmulti-harmonic-v1")
ROWS = (7845,3756,0,1983,4095,4096,6079,8127)
BUDGET = arb("7.18475e-5")
TARGET = arb("3e-9")
ORDERS=(3,5,7,9,12,16)
CAPS=(arb(1)/2,arb(2),arb(4))
ETAS=(arb(1)/2,arb(3)/4)
FOUR_PI=4*phase.PI


def upper(x):
    return str(x.upper())


def mirror(i):
    return i//N*N+N-1-i%N


def math_box_bound(data,center):
    _,_,transverse,lead,length=data
    gap=max(arb(0),(lead+phase.U*center).lower())
    d=(gap**2+transverse**2).sqrt().lower()
    if not d>0:
        return ()
    return (d/phase.U, tuple((d,length,arb(0)) for _ in (0,)), True)


def individual_bound(q,left,right,center):
    pieces=(closest_moving_release(q,left,right,center),
            closest_longitudinal(q,left,center),closest_longitudinal(q,right,center))
    root=min(edge.root_distance.lower() for edge in pieces)
    if not root>0 or not all(edge.distance>0 for edge in pieces):
        raise ValueError("Missing analytic root separation")
    return (root,tuple((edge.distance.lower(),edge.length,edge.length_velocity) for edge in pieces),False)


def panel_candidate(a,b,geometry):
    center=(a+b)/2
    width=(b-a)/2
    tolerance=(2*width/phase.TERMINAL*TARGET).lower()
    shape=geometry(center)
    if not shape:
        return None
    root,pieces,same_box=shape
    candidates={}
    for eta in ETAS:
        for cap in CAPS:
            radius=min((root*eta).lower(),(cap/phase.OMEGA).lower())
            ratio=(width/radius).upper()
            if not (0<ratio<arb(7)/8):
                continue
            grow=phase.OMEGA*(phase.OMEGA*radius).exp()
            penalty=(1+eta)/(1-eta)**3
            if same_box:
                d,length,_=pieces[0]
                # At a real age center, the translated release edge and both
                # longitudinal edges are outside the common receiver/source box.
                # The norm lower bound and affine speed are uniform on all edges.
                size=(length + 2*(phase.LENGTH-phase.U*center)+3*phase.U*radius)/d**2
            else:
                size=sum((length+velocity*radius)/d**2 for d,length,velocity in pieces)
            factor=(4*width*grow*penalty*size/FOUR_PI/(1-ratio)).upper()
            for n in ORDERS:
                error=(factor*ratio**(2*n)).upper()
                if error<=tolerance:
                    if n not in candidates or error<candidates[n]:
                        candidates[n]=error
                    break
    if not candidates:
        return None
    best=min(candidates)
    return best,candidates[best]


def schedule(geometry):
    total=arb(0)
    panels=[]
    stack=[(arb(0),phase.TERMINAL,0)]
    while stack:
        a,b,level=stack.pop()
        result=panel_candidate(a,b,geometry)
        if result is None:
            if level==26:
                raise ValueError(f"Uncertified near age subdivision: [{a}, {b}], geometry={geometry((a+b)/2)}")
            mid=(a+b)/2
            stack.extend(((mid,b,level+1),(a,mid,level+1)))
            continue
        order,error=result
        total+=error
        panels.append((a,b,order,level))
    if not total.upper()<=TARGET.lower():
        raise ValueError("Adaptive local widths exceed the coefficient allowance")
    return tuple(panels),total.upper()


def spans_for(q,releases):
    groups=[]
    for wing in range(2):
        pending=[(j,j+16) for j in range(16*(N//16-1),-1,-16)]
        while pending:
            i,j=pending.pop()
            strip=releases[wing*N+i:wing*N+j]
            data=group_data([q],[(a,b) for _,a,b in strip])
            if j-i==1 and max(data[2],data[3])<arb("0.005"):
                _,left,right=strip[0]
                groups.append((wing*N+i,strip,"individual",
                               lambda t,a=left,b=right:individual_bound(q,a,b,t)))
            elif data[2]>0 or data[3]>0:
                groups.append((wing*N+i,strip,"box",lambda t,d=data:math_box_bound(d,t)))
            else:
                mid=(i+j)//2
                pending.extend(((mid,j),(i,mid)))
    if [c for _,span,_,_ in groups for c,_,_ in span] != [c for c,_,_ in releases]:
        raise ValueError("Spatial classification lost a release column")
    return groups


@lru_cache
def rule(order):
    return [arb.legendre_p_root(order,j,weight=True) for j in range(order)]


def common_nodes(panels):
    columns=[]
    for a,b,n,_ in panels:
        c,h=(a+b)/2,(b-a)/2
        for root,w in rule(n):
            age=c+h*root
            u=h*w*(-phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*age).exp())
            columns.append((phase.U*age,u.real,u.imag))
    return tuple(Interval.balls(v)[None,None,:] for v in zip(*columns,strict=True))


def enclose_finite(q,span,nodes):
    qa=tuple(Interval.balls([x])[None,None,:] for x in q)
    end=[a for _,a,_ in span]+[span[-1][2]]
    te=tuple(Interval.balls(v)[None,:,None] for v in zip(*end,strict=True))
    kernel=cross_wing_kernels(qa,te,nodes[0],Interval.balls([FOUR_PI]))
    moving=coefficient_sum(kernel,nodes)
    term=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    terminal=Interval.balls([phase.project(q,phase.shift_x(b,phase.LENGTH),
                                          phase.shift_x(a,phase.LENGTH)).real for _,a,b in span])[None,:]
    return tuple(x+terminal*Interval.balls([y]) for x,y in zip(moving,(term.real,term.imag),strict=True))


def dyadic_lower(value):
    if value.lo<=0<=value.hi:
        return arb(0)
    return arb(float(min(abs(value.lo),abs(value.hi))))


def compare_to_stored(finite,old,static):
    # Do not round the stored-minus-static cancellation to one float.
    frozen_plus=Interval.exact(old.real)-Interval.exact(static)
    error_re=finite[0]-frozen_plus
    error_im=finite[1]-Interval.exact(old.imag)
    bound=(Interval.exact(error_re.mag())+Interval.exact(error_im.mag())).hi
    per_col=[arb(float(x)) for x in bound[0]]
    if not np.isfinite(bound).all():
        raise ValueError("Could not enclose the dynamic-plus-final archive residual")
    return per_col


def evaluate(row,points,strips,static,saved,remaining,check=True):
    start=monotonic()
    q=points[row]
    groups=spans_for(q,strips)
    scheduled=[]
    for first,span,kind,bound in groups:
        try:
            scheduled.append((first,span,kind,*schedule(bound)))
        except ValueError as exc:
            raise ValueError(f"row={row} first={first} count={len(span)} class={kind}") from exc
    schedule_at=monotonic()
    sums=[arb(0),arb(0)]
    analytic=arb(0)
    order_hist=Counter()
    node_calls=0
    near=0
    finite_by_col={}
    for first,span,kind,panels,rem in scheduled:
        nodes=common_nodes(panels)
        finite=enclose_finite(q,span,nodes)
        node_calls+=nodes[0].lo.size*(2*len(span)+1)
        order_hist.update(p[2] for p in panels)
        analytic+=len(span)*rem
        near+=len(span)*(kind=="individual")
        section=slice(first,first+len(span))
        for side in range(2):
            sums[side]+=sum(compare_to_stored(finite,saved[side,section],static[side,section]))+len(span)*rem
        for j,c in enumerate(span):
            finite_by_col[first+j]=(finite[0][0,j],finite[1][0,j],rem,kind)
    eval_at=monotonic()
    omission=0
    checked={}
    for kind in (("individual","box") if check else ()):
        choices=[i for i,v in finite_by_col.items() if v[3]==kind]
        if not choices:
            continue
        for j in (choices[0],choices[len(choices)//2]):
            if j in checked:
                continue
            _,a,b=strips[j]
            re,im,err,_=finite_by_col[j]
            truth=phase.age_coefficient(q,a,b)
            rec_re=Interval.balls([truth.real])[0]
            rec_im=Interval.balls([truth.imag])[0]
            dre=re-rec_re
            dim=im-rec_im
            if max(dyadic_lower(dre),dyadic_lower(dim))>err:
                raise ValueError("Independent continuous coefficient missed the adaptive certificate")
            omission+=int(max(dyadic_lower(dre),dyadic_lower(dim))>0)
            checked[j]=kind
    if len(finite_by_col)!=2*N or not all(v.upper()<remaining for v in sums):
        raise ValueError("Pilot did not attain the available dynamic error range")
    return dict(row=row,mirror=mirror(row),source_group_count=len(groups),near_individual_columns=near,
                near_box_columns=2*N-near,age_panels_by_order=order_hist,
                moving_edge_node_calls=node_calls,total_analytic_l1_upper=upper(analytic),
                dynamic_plus_addition_l1_upper=[upper(s) for s in sums],
                continuous_controls=checked,zero_remainder_refuted=omission,
                scheduling_seconds=schedule_at-start,interval_evaluation_seconds=eval_at-schedule_at,
                independent_checks_seconds=monotonic()-eval_at)


def midpoint_control(point, strip):
    _,a,b=strip
    lo,hi=arb(1),arb(1)+arb(1)/20
    center=(lo+hi)/2
    estimate=(hi-lo)*moving(point,a,b,center)
    exact=independent_age_part(point,a,b,lo,hi)
    difference=abs(estimate-exact)
    if not difference.lower()>0:
        raise ValueError("The omitted-remainder control must fail")
    return str(difference.lower())


def verify_mirror(points,strips):
    def equal(p,q):
        return all(x.overlaps(y) for x,y in zip(p,(q[0],-q[1],q[2]),strict=True))

    for i,p in enumerate(points):
        if not equal(p,points[mirror(i)]):
            raise ValueError("Mathematical receiver reflection differs")
    for i,(_,a,b) in enumerate(strips):
        _,c,d=strips[mirror(i)]
        if not (equal(a,d) and equal(b,c)):
            raise ValueError("Mathematical release reflection differs")


def allowance(repo):
    static_proof=repo/BASE/"static-all-mirror-roundoff-v1"
    static_raw=(static_proof/"full-summary.json").read_bytes()
    static_sha=next(line.split()[0] for line in (static_proof/"SHA256SUMS").read_text().splitlines()
                    if line.split()[-1]=="full-summary.json")
    if sha256(static_raw).hexdigest()!=static_sha:
        raise ValueError("Static budget evidence changed")
    static_budget=json.loads(static_raw)["maxima"]["static_l1"]
    return (BUDGET-arb(max(q[1] for q in static_budget.values()))).lower()


def main(repo,archive,rows):
    start=monotonic()
    with archive.open("rb") as f:
        if file_digest(f,"sha256").hexdigest()!=Q48_SHA:
            raise ValueError("Different Gauss48 archive")
    saved=np.load(archive,mmap_mode="r",allow_pickle=False)
    remaining=allowance(repo)
    _,_,strips,points=phase.geometry(M,N)
    verify_mirror(points,strips)
    ref,_=horizontal_wake.load_inputs(repo)
    _,coords,normals,_,panels=ref.received_context(0,M,N)
    columns=np.array([c for c,_,_ in strips])
    mirror_columns=np.array([mirror(int(c)) for c in columns])
    records=[]
    for i in rows:
        ids=[i,mirror(i)]
        ref_static=ref.ring_projection(coords[ids],normals[ids],panels,0)
        section_static=np.stack((ref_static[0,columns],ref_static[1,mirror_columns]))
        section_archive=np.stack((saved[i,columns],saved[ids[1],mirror_columns]))
        records.append(evaluate(i,points,strips,section_static,section_archive,remaining))
        print(f"dynamic {i} proof complete",flush=True,file=sys.stderr)
    lost_remainder=midpoint_control(points[rows[0]],strips[-1])
    print(json.dumps(dict(results=records,available_dynamic_plus_addition_l1=str(remaining),
                          omission_midpoint_reference_difference_lower=lost_remainder,
                          total_seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("--rows",type=int,nargs="+",default=ROWS)
    args=p.parse_args()
    main(args.repo,args.archive,args.rows)
