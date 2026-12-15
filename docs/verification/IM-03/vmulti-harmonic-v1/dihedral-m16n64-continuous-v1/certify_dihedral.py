"""Certify all original coefficients with 3D closed edges and age intervals."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import file_digest, sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import adaptive_dynamic as age
from batch_bridge import Interval, coefficient_sum
import certify_phase as phase
from closed_edge_reuse import Topology
import dihedral_small as three
import dihedral_wake
from group_age_bound import group_data
from individual_root_probe import closest_longitudinal, closest_moving_release
import static_sweep

STATE=None
NORMALS=None
CORE=None
CAP=arb("1e-5")


def geometry(repo,m,n):
    ref,_=dihedral_wake.load_driver(repo).load_inputs(repo)
    _,q64,normal64,b64,panels=ref.received_context(5,m,n)
    physical,closed,release,flat=phase.geometry(m,n)
    half=m*n
    norm=[three.normal(v,i<half) for i,v in enumerate(flat)]
    q=[three.shifted(v,i<half) for i,v in enumerate(flat)]
    closed=[tuple(three.shifted(v,i<half) for v in f) for i,f in enumerate(closed)]
    strips=[(j,three.shifted(a,j<half),three.shifted(b,j<half)) for j,a,b in release]
    b=phase.inputs(q)
    for i,n_i in enumerate(norm):
        for j in range(4):
            b[i,j]*=n_i[2]
    l=phase.load_map(physical,m,n)
    mid=lambda array: np.array([[float(v.mid()) for v in p] for p in array])
    if (np.max(abs(q64-mid(q)))>1e-12 or np.max(abs(normal64-mid(norm)))>1e-12
            or np.max(abs(b64-phase.centered(b)))>1e-12):
        raise ValueError("Independent 5-degree endpoint, normal, or input mismatch")
    owners=np.array([i//n*n+n-1-i%n for i in range(2*half)])
    static_sweep.ideal_reflection(q,closed,owners)
    for i in range(2*half):
        target=norm[owners[i]]
        nx,ny,nz=norm[i]
        if not all(x.overlaps(y) for x,y in zip((nx,-ny,nz),target,strict=True)):
            raise ValueError("Original 3D projected normal reflection differs")
    age.N=n
    age.verify_mirror(q,strips)
    return ref,q,norm,Topology(m,n,closed,strips),b,l,q64,normal64,panels,owners


def box_bound(data,t):
    _,_,transverse,lead,length=data
    gap=max(arb(0),(lead+phase.U*t).lower())
    distance=(gap**2+transverse**2+CORE**2).sqrt().lower()
    if not distance>0:
        raise ValueError("Missing positive separation for 3D source box")
    return distance/phase.U,((distance,length,arb(0)),),True


def individual(q,a,b,t):
    shapes=(closest_moving_release(q,a,b,t),closest_longitudinal(q,a,t),
            closest_longitudinal(q,b,t))
    data=tuple(((p.distance**2+CORE**2).sqrt().lower(),p.length,p.length_velocity)
               for p in shapes)
    if not all(d>0 for d,_,_ in data):
        raise ValueError("No separated real segment for 3D root certificate")
    return min(d for d,_,_ in data)/phase.U,data,False



def spans(q,releases):
    n=len(releases)//2
    width=min(16,n)
    result=[]
    for i in range(0,len(releases),width):
        pending=[(i,i+width)]
        while pending:
            first,last=pending.pop()
            group=releases[first:last]
            data=group_data([q],[(a,b) for _,a,b in group])
            if last-first==1 and max(data[2],data[3])<arb("0.005"):
                _,a,b=group[0]
                result.append((first,group,"individual",
                               lambda t,left=a,right=b:individual(q,left,right,t)))
            elif data[2]>0 or data[3]>0:
                result.append((first,group,"box",lambda t,d=data:box_bound(d,t)))
            else:
                mid=(first+last)//2
                pending.extend(((mid,last),(first,mid)))
    if [j for _,group,_,_ in result for j,_,_ in group]!=[j for j,_,_ in releases]:
        raise ValueError("A 3D age group lost an original column")
    return result


def finite(q,strips,nodes):
    qn=tuple(Interval.balls([x])[None,None,:] for x in q)
    nx,ny,nz=[Interval.balls([x]) for x in NORMALS[id(q)]]
    endpoints=[a for _,a,_ in strips]+[strips[-1][2]]
    ex,ey,ez=tuple(Interval.balls(v)[None,:,None] for v in zip(*endpoints,strict=True))
    dx,dy,dz=(x-y for x,y in zip(qn,(ex,ey,ez),strict=True))
    core2=Interval.balls([CORE**2])
    pi4=Interval.balls([4*phase.PI])
    shift=nodes[0]
    head=dx-shift
    length=Interval.exact(128)
    tail=dx-length

    def edge(x,y,z,a,b,c,cross):
        rr=(x.square()+y.square()+z.square()+core2).sqrt()
        ss=(a.square()+b.square()+c.square()+core2).sqrt()
        rs=rr*ss
        return cross*(rr+ss)/(pi4*rs*(rs+x*a+y*b+z*c+core2))

    x,y,z=head[:,:-1],dy[:,:-1],dz[:,:-1]
    a,b,c=head[:,1:],dy[:,1:],dz[:,1:]
    cross=nx*(y*c-z*b)+ny*(z*a-x*c)+nz*(x*b-y*a)
    transverse=edge(x,y,z,a,b,c,cross)
    stream=edge(head,dy,dz,tail,dy,dz,(length-shift)*(nz*dy-ny*dz))
    movement=coefficient_sum(transverse+stream[:,1:]-stream[:,:-1],nodes)
    normal=NORMALS[id(q)]
    terminal=Interval.balls([three.projection(
        q,normal,phase.shift_x(b,phase.LENGTH),phase.shift_x(a,phase.LENGTH),CORE).real
        for _,a,b in strips])[None,:]
    harmonic=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    return tuple(a+terminal*Interval.balls([h]) for a,h in zip(
        movement,(harmonic.real,harmonic.imag),strict=True))


def reference(q,a,b):
    return three.age_column(q,NORMALS[id(q)],a,b,CORE)


def worker(representatives):
    m,n,q,normal,topo,q64,n64,panels,mirror,ref,raw,control=STATE
    ids=np.array([j for k in representatives for j in (k,mirror[k])])
    exact_static=ref.ring_projection(q64[ids],n64[ids],panels,float(CORE.mid()))
    qt=raw[ids]
    columns=np.array([j for j,_,_ in topo.release])
    mapped=set(columns)
    bounds=[]
    for number,i in enumerate(representatives):
        j=mirror[i]
        start=2*number
        base=exact_static[start:start+2]
        exact=[three.projection(q[i],normal[i],a,b,CORE).real for a,b in topo.edges]
        a,b=arb(0),arb(0)
        for k,parts in enumerate(topo.faces):
            k1=mirror[k]
            computed=sum(s*exact[e] for e,s in parts)
            if k in (i,j,0,len(q)-1):
                for row,col in ((i,k),(j,k1)):
                    direct=sum(three.projection(q[row],normal[row],x,y,CORE).real
                               for x,y in phase.edges(control[col]))
                    if not direct.overlaps(computed):
                        raise ValueError("3D signed shared edge disagrees with direct closure")
            if k in mapped:
                left,right=base[0,k],base[1,k1]
            else:
                left,right=qt[start,k],qt[start+1,k1]
                if left.imag or right.imag:
                    raise ValueError("Non-TE archive contains wake contribution")
            a+=abs(computed-arb(float(left.real))).upper()
            b+=abs(computed-arb(float(right.real))).upper()
        # The second column order reverses within each emitting wing.
        oriented=np.stack((qt[start,columns],qt[start+1,mirror[columns]]))
        paired=np.stack((base[0,columns],base[1,mirror[columns]]))
        r=age.evaluate(i,q,topo.release,paired,oriented,CAP,check=i in control_rows(m,n))
        result=dict(row=int(i),mirror=int(j),static=[str(a.upper()),str(b.upper())])
        for key in ("near_individual_columns","near_box_columns","moving_edge_node_calls",
                    "total_analytic_l1_upper","dynamic_plus_addition_l1_upper",
                    "continuous_controls","zero_remainder_refuted"):
            result[key]=r[key]
        bounds.append(result)
    return bounds


def control_rows(m,n):
    size=2*m*n
    return (0,n//2-1,(m-1)*n,size//2,size//2+n//2-1,size-n,size-n//2-1)


def digest(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def main(repo,archive,out,limit):
    global STATE,NORMALS,CORE
    owner=json.loads((archive/"archive.json").read_bytes())
    arc=archive/"q-positive-48.npy"
    if digest(arc)!=owner["raw_sha256"]:
        raise ValueError("3D archive identity changed")
    angle,m,n=owner["case"]
    if angle!=5 or [m,n] not in ([2,8],[16,64]):
        raise ValueError("Missing matched 5-degree grid")
    core=owner["core_m"]
    if core not in (0.,1e-5):
        raise ValueError("Wrong kernel")
    CORE=arb(0) if core==0. else arb("1e-5")
    ref,q,normal,topo,_,_,q64,n64,panels,mirror=geometry(repo,m,n)
    _,closed,_,_=phase.geometry(m,n)
    control=[tuple(three.shifted(v,i<m*n) for v in f) for i,f in enumerate(closed)]
    raw=np.load(arc,mmap_mode="r",allow_pickle=False)
    if raw.shape!=(2*m*n,2*m*n) or raw.dtype!=np.complex128:
        raise ValueError("Unexpected 3D archive dimensions")
    NORMALS={id(x):nj for x,nj in zip(q,normal,strict=True)}
    age.TARGET=arb("3e-9")
    age.math_box_bound=box_bound
    age.individual_bound=individual
    age.enclose_finite=finite
    age.spans_for=spans
    phase.age_coefficient=reference
    STATE=m,n,q,normal,topo,q64,n64,panels,mirror,ref,raw,control
    reps=[i for i in range(len(q)) if i%n<n//2]
    if limit:
        reps=list(control_rows(m,n))
    groups=[reps[j:j+16] for j in range(0,len(reps),16)]
    out.mkdir(parents=True,exist_ok=True)
    ticket=dict(source_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                archive_sha256=owner["raw_sha256"],case=[angle,m,n],core_m=core,
                representative_count=len(reps),full=not limit)
    card=out/"ticket.json"
    if card.exists() and json.loads(card.read_bytes())!=ticket:
        raise ValueError("Restart uses different 3D proof inputs")
    static_sweep.atomic_byte_output(card,static_sweep.canonical(ticket))
    start=monotonic()
    results={}
    rss=static_sweep.sample_process_rss()
    jobs=[]
    for i,group in enumerate(groups):
        pin=out/f"block-{i:04}.json"
        if pin.exists():
            raw=pin.read_bytes()
            data=json.loads(raw)
            if (sha256(static_sweep.canonical(data["rows"])).hexdigest()!=data["sha256"]
                    or [r["row"] for r in data["rows"]]!=group):
                raise ValueError("Corrupt 3D proof receipt")
            results[i]=data["rows"]
        else:
            jobs.append((i,group))
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as pool:
        pending=iter(jobs)
        active={}
        def submit():
            nxt=next(pending,None)
            if nxt:
                i,rows=nxt
                active[pool.submit(worker,rows)]=i
        for _ in range(4):
            submit()
        while active:
            ready,_=wait(active,return_when=FIRST_COMPLETED,timeout=5)
            rss=max(rss,static_sweep.sample_process_rss())
            if rss>4*1024**2 or monotonic()-start>1800:
                raise ValueError("3D proof resource limit")
            for done in ready:
                i=active.pop(done)
                row=done.result()
                results[i]=row
                record=dict(rows=row,sha256=sha256(static_sweep.canonical(row)).hexdigest())
                static_sweep.atomic_byte_output(out/f"block-{i:04}.json",static_sweep.canonical(record))
                print(f"3D {core:g} [{len(results)}/{len(groups)}]",flush=True)
                submit()
    maximum=[]
    controls=nodes=0
    seen=set()
    all_rows=[row for k in sorted(results) for row in results[k]]
    for r in all_rows:
        if r["near_individual_columns"]+r["near_box_columns"]!=2*n:
            raise ValueError("Some original TE coefficient is absent")
        controls+=len(r["continuous_controls"])
        nodes+=r["moving_edge_node_calls"]
        for i,s,d in zip((r["row"],r["mirror"]),r["static"],
                         r["dynamic_plus_addition_l1_upper"],strict=True):
            if i in seen or not arb(d).upper()>=arb(r["total_analytic_l1_upper"]).lower():
                raise ValueError("Mirrored owner or remainder missing")
            seen.add(i)
            maximum.append(((arb(s).upper()+arb(d).upper()).upper(),i))
    if len(seen)!=2*len(reps) or (not limit and seen!=set(range(2*m*n))):
        raise ValueError("Lost original claimed 3D coefficients")
    bound,worst=max(maximum)
    complete=static_sweep.canonical(all_rows)
    result=dict(**ticket,original_rows=len(seen),static_coefficients=len(seen)*2*m*n,
                release_coefficients=len(seen)*2*n,direct_controls=controls,
                analytic_age_nodes=nodes,operator_delta_upper=str(bound),worst_row=worst,
                data_sha256=sha256(complete).hexdigest(),elapsed_seconds=monotonic()-start,
                peak_aggregate_rss_kib=rss)
    static_sweep.atomic_byte_output(out/"numeric.json",complete)
    static_sweep.atomic_byte_output(out/"summary.json",static_sweep.canonical(result))
    print(json.dumps(result,indent=2),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--probe",action="store_true")
    a=p.parse_args()
    main(a.repo,a.archive,a.out,a.probe)
