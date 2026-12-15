"""Independent positive-core closed rings and adaptive age remainders."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import file_digest,sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import acb,arb
import numpy as np

import adaptive_batch
import adaptive_dynamic as age
from batch_bridge import Interval,coefficient_sum
import certify_phase as phase
from individual_root_probe import closest_longitudinal,closest_moving_release
import m64_operator_sweep
import static_sweep

CORE=arb("1e-5")
CORE_REAL=1e-5
FOUR_PI=4*phase.PI
EPS2=CORE*CORE
TARGET=arb("1e-6")
M,N=32,128
SIZE=2*M*N


def project(q,a,b,analytic=False):
    # Integrate (r x edge) / (r^2 + eps^2)^(3/2) in the edge parameter.
    # The squared lengths and dot are those of the augmented four-vector;
    # the output numerator retains only the physical y-x plane cross product.
    d,e=phase.sub(q,a),phase.sub(q,b)
    rr=acb(phase.dot(d,d)+EPS2).sqrt(analytic=analytic)
    ss=acb(phase.dot(e,e)+EPS2).sqrt(analytic=analytic)
    cross=d[0]*e[1]-d[1]*e[0]
    return cross*(rr+ss)/(FOUR_PI*rr*ss*(rr*ss+phase.dot(d,e)+EPS2))


def independent_age(q,a,b):
    terminal_a=phase.shift_x(a,phase.LENGTH)
    terminal_b=phase.shift_x(b,phase.LENGTH)
    terminal=project(q,terminal_b,terminal_a)
    def integrand(t,analytic):
        p,r=phase.shift_x(a,phase.U*t),phase.shift_x(b,phase.U*t)
        value=project(q,p,r,analytic)+project(q,r,terminal_b,analytic)+project(q,terminal_a,p,analytic)
        return -phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*t).exp()*(value+terminal)
    answer=acb.integral(integrand,0,phase.TERMINAL,abs_tol=arb("1e-17"),rel_tol=arb("1e-17"),
                        eval_limit=50_000,depth_limit=45)
    if not answer.is_finite():
        raise ValueError("Unresolved independently integrated positive-core wake coefficient")
    return answer


def box_shape(data,t):
    _,_,transverse,lead,length=data
    axial=max(arb(0),(lead+phase.U*t).lower())
    clearance=(axial**2+transverse**2+EPS2).sqrt().lower()
    if not clearance>0:
        raise ValueError("Positive-core box does not separate in augmented space")
    return (clearance/phase.U,((clearance,length,arb(0)),),True)


def single_shape(q,a,b,t):
    parts=(closest_moving_release(q,a,b,t),closest_longitudinal(q,a,t),
           closest_longitudinal(q,b,t))
    # The real segment separation uses the core in every branch. Speeds are
    # bounded by U; the complex quadratic roots are thus no closer than d/U.
    bounds=tuple(((v.distance**2+EPS2).sqrt().lower(),v.length,v.length_velocity) for v in parts)
    if not all(d>0 for d,_,_ in bounds):
        raise ValueError("No positive-core distance lower bound")
    return min(d for d,_,_ in bounds)/phase.U,bounds,False


def kernels(q,endpoint,shift):
    x,y,z=q
    u,v,w=endpoint
    left_x,right_x=x-u[:,:-1],x-u[:,1:]
    left_y,right_y=y-v[:,:-1],y-v[:,1:]
    height=z-w
    eps=Interval.balls([EPS2])
    pi4=Interval.balls([FOUR_PI])

    def edge(x1,y1,x2,y2,height,cross):
        augmented=height.square()+eps
        a=(x1.square()+y1.square()+augmented).sqrt()
        b=(x2.square()+y2.square()+augmented).sqrt()
        ab=a*b
        return cross*(a+b)/(pi4*ab*(ab+x1*x2+y1*y2+augmented))

    release=edge(left_x-shift,left_y,right_x-shift,right_y,height[:,:-1],
                 left_x*right_y-right_x*left_y+shift*(left_y-right_y))
    dx,dy=x-u,y-v
    length=Interval.exact(128)
    longitudinal=edge(dx-shift,dy,dx-length,dy,height,(length-shift)*dy)
    return release+longitudinal[:,1:]-longitudinal[:,:-1]


def finite(q,span,nodes):
    q0=tuple(Interval.balls([x])[None,None,:] for x in q)
    points=[a for _,a,_ in span]+[span[-1][2]]
    edges=tuple(Interval.balls(a)[None,:,None] for a in zip(*points,strict=True))
    moving=coefficient_sum(kernels(q0,edges,nodes[0]),nodes)
    static=Interval.balls([project(q,phase.shift_x(b,phase.LENGTH),phase.shift_x(a,phase.LENGTH)).real
                           for _,a,b in span])[None,:]
    weight=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    return tuple(x+static*Interval.balls([y]) for x,y in zip(moving,(weight.real,weight.imag),strict=True))


def static_edges(q,edges):
    return [project(q,a,b).real for a,b in edges]


def check_closed(v,q,face):
    own=sum(project(q,a,b).real for a,b in phase.edges(face))
    if not v.overlaps(own):
        raise ValueError("Positive-core static signed-edge sum differs from independent closed ring")


def configure(repo,path,digest):
    static_sweep.Q48_SHA=digest
    static_sweep.load_shared(repo,path)
    data=static_sweep.SHARED
    # Reuse the allocation, exact row IDs, frozen arithmetic route, and
    # coverage checks. The core mathematics is supplied here.
    frozen_ring=data["ref"].ring_projection
    data["ref"].ring_projection=lambda q,n,faces,_:frozen_ring(q,n,faces,CORE_REAL)
    static_sweep.project_closed=static_edges
    static_sweep.first_control=check_closed
    age.math_box_bound=box_shape
    age.individual_bound=single_shape
    age.enclose_finite=finite
    phase.age_coefficient=independent_age
    age.verify_mirror(data["points"],data["topo"].release)
    adaptive_batch.CONTEXT=(data,TARGET)
    adaptive_batch.CONTROL_ROWS=(0,4095,4096,6079,7845,8064,8127)
    return data


def campaign(repo,path,full,out):
    import hashlib
    signed=json.loads((path.parent.parent/"full-assembly.json").read_bytes())
    digest=signed["raw_sha256"]
    if signed["angle"]!=0 or signed["core_m"]!=CORE_REAL or signed["rows"]!=SIZE:
        raise ValueError("Positive frozen archive is for another physical Case")
    start=monotonic()
    configure(repo,path,digest)
    if full:
        ids=static_sweep.selected_rows("full")
    else:
        ids=[k*N+j for k,lo in ((31,0),(31,48),(63,0),(63,48)) for j in range(lo,lo+16)]
    tasks=dict(static_sweep.batches(ids))
    out.mkdir(parents=True,exist_ok=True)
    ticket=dict(archive_sha256=digest,full=full,representative_rows=ids,
                core_m="1e-5",source_sha256=sha256(Path(__file__).read_bytes()).hexdigest())
    card=out/"ticket.json"
    if card.exists():
        if card.read_bytes()!=static_sweep.canonical(ticket):
            raise ValueError("Positive proof ticket changed")
    else:
        static_sweep.atomic_byte_output(card,static_sweep.canonical(ticket))
    data={}
    times=[]
    for k,rows in tasks.items():
        chunk=out/f"chunk-{k:03}.json"
        if chunk.exists():
            r=json.loads(chunk.read_bytes())
            if hashlib.sha256(static_sweep.canonical(r["record"])).hexdigest()!=r["sha256"]:
                raise ValueError("Changed stored positive proof chunk")
            m64_operator_sweep.validate(r["record"],rows)
            data[k]=r["record"]
            times.append(r["timing"])
    at=monotonic()
    peak=static_sweep.sample_process_rss()
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as pool:
        pending=iter((k,r) for k,r in tasks.items() if k not in data)
        active={}
        def submit():
            try:
                k,r=next(pending)
            except StopIteration:
                return
            active[pool.submit(m64_operator_sweep.worker,r)]=k
        for _ in range(4):
            submit()
        while active:
            ready,_=wait(active,return_when=FIRST_COMPLETED,timeout=5)
            peak=max(peak,static_sweep.sample_process_rss())
            if peak>6*1024**2 or monotonic()-at>1800:
                raise ValueError("Positive-core proof resource limit")
            for a in ready:
                k=active.pop(a)
                record,timing=a.result()
                m64_operator_sweep.validate(record,tasks[k])
                data[k]=record
                times.append(timing)
                r=dict(record=record,timing=timing,sha256=sha256(static_sweep.canonical(record)).hexdigest())
                static_sweep.atomic_byte_output(out/f"chunk-{k:03}.json",static_sweep.canonical(r))
                print(f"positive operators {len(data)}/{len(tasks)} batches",flush=True)
                submit()
    if len(data)!=len(tasks):
        raise ValueError("Positive proof not complete")
    statics=[p for k in sorted(data) for p in data[k]["static"]]
    dynamics=[r for k in sorted(data) for r in data[k]["dynamic"]]
    packed=static_sweep.canonical(dict(static=statics,dynamic=dynamics))
    maximum=arb(0)
    row_max=None
    for pair,wake in zip(statics,dynamics,strict=True):
        for side,record in enumerate(pair):
            total=(arb(record[1])+arb(wake["dynamic_plus_addition_l1_upper"][side]).upper()).upper()
            if total>maximum:
                maximum,row_max=total,record[0]
    summary=dict(representative_rows=len(statics),original_rows=2*len(statics),
                 static_coefficients=2*len(statics)*SIZE,release_coefficients=2*len(statics)*256,
                 maximum=[row_max,str(maximum)],positive_direct_wake_controls=sum(
                     len(r["continuous_controls"]) for r in dynamics),
                 moving_nodes=sum(r["moving_edge_node_calls"] for r in dynamics),
                 individual_near_columns=sum(r["near_individual_columns"] for r in dynamics),
                 numeric_sha256=sha256(packed).hexdigest())
    timing=dict(setup_seconds=at-start,compute_seconds=monotonic()-at,
                peak_aggregate_rss_kib=peak,max_worker_rss_kib=max(r["max_worker_rss"] for r in times))
    static_sweep.atomic_byte_output(out/"numeric.json",packed)
    static_sweep.atomic_byte_output(out/"summary.json",static_sweep.canonical(summary))
    static_sweep.atomic_byte_output(out/"timing.json",static_sweep.canonical(timing))


def direct_pilot():
    _,closed,release,points=phase.geometry(M,N)
    result=[]
    for row,first in ((8064,128),(8127,190),(6079,0),(3756,127)):
        q=points[row]
        cols=release[first:first+1]
        _,a,b=cols[0]
        analytic=lambda t:single_shape(q,a,b,t)
        panels,error=age.schedule(analytic)
        value=finite(q,cols,age.common_nodes(panels))
        reference=independent_age(q,a,b)
        re=value[0]-Interval.balls([reference.real])[None,:]
        im=value[1]-Interval.balls([reference.imag])[None,:]
        if max(age.dyadic_lower(re[0,0]),age.dyadic_lower(im[0,0]))>error:
            raise ValueError("Positive analytic age proof missed its independent integral")
        result.append(dict(row=row,column=cols[0][0],panels=len(panels),continuum_remainder=str(error),
                           independently_certified_dynamic=str(reference),
                           static_positive=str(sum(project(q,v,w) for v,w in phase.edges(closed[cols[0][0]])))))
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("matrix",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("mode",choices=("direct","pilot","full"))
    a=p.parse_args()
    if a.mode=="direct":
        direct_pilot()
    else:
        campaign(a.repo,a.matrix,a.mode=="full",a.out)
