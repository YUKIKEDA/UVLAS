"""Full M64 static and continuous-wake proof, with auditable mirrored records."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import adaptive_batch
import adaptive_dynamic
import static_sweep
from inverse_probe import M64_SHA

CONTEXT=None
TARGET=arb("1e-6")
COVERED={(63,0),(63,48),(127,0),(127,48)}
OPERATOR_RSS_KIB=6*1024**2
TIME_LIMIT=2100


def geom_selection(repo):
    ref,_=adaptive_dynamic.horizontal_wake.load_inputs(repo)
    wings,q,_,_,_=ref.received_context(0,64,128)
    edge_start=np.concatenate([w[-1,:-1] for w in wings])
    edge_end=np.concatenate([w[-1,1:] for w in wings])
    endpoint=np.concatenate([w[-1] for w in wings])
    far=endpoint+np.asarray((128,0,0))
    points=[j for k in range(128) for j in range(k*128,k*128+64)]

    def point_line_min(rows,a,b):
        edge=b-a
        v=q[rows,None,:]-a[None,:,:]
        projection=np.einsum("qec,ec->qe",v,edge)/(edge*edge).sum(1)
        delta=v-np.clip(projection,0,1)[:,:,None]*edge
        return np.min((delta*delta).sum(axis=2),axis=1)

    ranked=[]
    for offset in range(0,len(points),64):
        batch=points[offset:offset+64]
        rr=point_line_min(batch,edge_start,edge_end)
        vv=point_line_min(batch,endpoint,far)
        for i,r,l in zip(batch,rr,vv,strict=True):
            key=(i//128,(i%128)//16*16)
            if key not in COVERED:
                ranked.append((min(float(r),float(l)),i,key,float(r),float(l)))
    chosen={}
    for measure,i,key,r,l in sorted(ranked):
        if key in chosen:
            continue
        chosen[key]=(i,r,l)
        if len(chosen)==4:
            break
    return chosen


def load(repo,path):
    global CONTEXT
    static_sweep.M=64
    static_sweep.SIZE=16384
    static_sweep.Q48_SHA=M64_SHA
    adaptive_dynamic.M=64
    static_sweep.load_shared(repo,path)
    data=static_sweep.SHARED
    adaptive_dynamic.verify_mirror(data["points"],data["topo"].release)
    adaptive_batch.CONTEXT=(data,TARGET)
    adaptive_batch.CONTROL_ROWS=(8064,8127,16256,16319,8131,16320)
    CONTEXT=data


def worker(rows):
    started=monotonic()
    static,st=static_sweep.evaluate_chunk(rows)
    static_at=monotonic()
    dynamic,dt=adaptive_batch.compute(rows)
    return dict(static=static,dynamic=dynamic),dict(
        static_seconds=static_at-started,dynamic_seconds=monotonic()-static_at,
        max_worker_rss=max(st["worker_peak_rss_kib"],dt["worker_peak_rss_kib"]))


def validate(record,rows):
    static_sweep.valid_receipt(record["static"],rows)
    adaptive_batch.validate(record["dynamic"],rows,TARGET)
    for above,r in zip(record["static"],record["dynamic"],strict=True):
        for rside,static in enumerate(above):
            value=arb(r["dynamic_plus_addition_l1_upper"][rside]).upper()+arb(static[1])
            if not value.upper()<TARGET.lower():
                raise ValueError(f"M64 whole operator diagnostic range exceeded at {static[0]}")


def run(args):
    started=monotonic()
    if args.mode=="near":
        chosen=geom_selection(args.repo)
        rows=[ch*128+j for (ch,start) in sorted(chosen) for j in range(start,start+16)]
    else:
        chosen={}
        rows=[k*128+j for k in range(128) for j in range(64)]
    load(args.repo,args.archive)
    tasks=dict(static_sweep.batches(rows))
    args.out.mkdir(parents=True,exist_ok=True)
    ticket=dict(mode=args.mode,representative_rows=rows,archive_sha256=M64_SHA,
                wrapper_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                age_sha256=sha256(Path(adaptive_dynamic.__file__).read_bytes()).hexdigest(),
                archive_rounded_static_sha256=sha256(Path(static_sweep.__file__).read_bytes()).hexdigest(),
                adaptive_parallel_sha256=sha256(Path(adaptive_batch.__file__).read_bytes()).hexdigest())
    ticket_path=args.out/"ticket.json"
    if ticket_path.exists():
        if not args.resume or ticket_path.read_bytes()!=static_sweep.canonical(ticket):
            raise ValueError("Different M64 operator owner or implementation")
    else:
        static_sweep.atomic_byte_output(ticket_path,static_sweep.canonical(ticket))
    evidence={}
    timings=[]
    for key,rows_subset in tasks.items():
        path=args.out/f"chunk-{key:03}.json"
        if args.resume and path.exists():
            r=json.loads(path.read_bytes())
            record=r["record"]
            if r["sha256"]!=sha256(static_sweep.canonical(record)).hexdigest():
                raise ValueError("Unreadable M64 row receipt")
            validate(record,rows_subset)
            evidence[key]=record
            timings.append(r["timing"])
    begin=monotonic()
    peak=static_sweep.sample_process_rss()
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as pool:
        todo=iter((k,r) for k,r in tasks.items() if k not in evidence)
        assigned={}
        def submit():
            try:
                k,batch=next(todo)
            except StopIteration:
                return
            assigned[pool.submit(worker,batch)]=k
        for _ in range(4):
            submit()
        while assigned:
            done,_=wait(assigned,timeout=5,return_when=FIRST_COMPLETED)
            peak=max(peak,static_sweep.sample_process_rss())
            if peak>OPERATOR_RSS_KIB or monotonic()-begin>TIME_LIMIT:
                raise ValueError("M64 operator resource limit reached")
            for f in done:
                i=assigned.pop(f)
                record,timing=f.result()
                validate(record,tasks[i])
                timing=dict(timing)
                evidence[i]=record
                timings.append(timing)
                sha=sha256(static_sweep.canonical(record)).hexdigest()
                data=static_sweep.canonical(dict(record=record,sha256=sha,timing=timing))
                static_sweep.atomic_byte_output(args.out/f"chunk-{i:03}.json",data)
                print(f"M64 operator {args.mode} complete={len(evidence)}/{len(tasks)}",flush=True)
                submit()
    if len(evidence)!=len(tasks):
        raise ValueError("Incomplete M64 operator")
    static_rows=[pair for k in sorted(evidence) for pair in evidence[k]["static"]]
    dynamic_rows=[pair for k in sorted(evidence) for pair in evidence[k]["dynamic"]]
    both=static_sweep.canonical(dict(static=static_rows,dynamic=dynamic_rows))
    static_sweep.atomic_byte_output(args.out/"numeric.json",both)
    maximal=(arb(0),None)
    static_max=(arb(0),None)
    dynamic_max=(arb(0),None)
    for p,r in zip(static_rows,dynamic_rows,strict=True):
        for member,a in enumerate(p):
            x=arb(a[1])
            y=arb(r["dynamic_plus_addition_l1_upper"][member]).upper()
            if (x+y).upper()>maximal[0]:
                maximal=((x+y).upper(),a[0])
            if x>static_max[0]:
                static_max=(x,a[0])
            if y>dynamic_max[0]:
                dynamic_max=(y,a[0])
    summary=dict(representative_rows=len(static_rows),ordinary_rows=2*len(static_rows),
                 exact_static_coefficients=2*len(static_rows)*16384,
                 dynamic_coefficients=2*len(static_rows)*256,
                 static_max=[static_max[1],str(static_max[0])],
                 dynamic_max=[dynamic_max[1],str(dynamic_max[0])],
                 combined_max=[maximal[1],str(maximal[0])],
                 independent_continuous_columns_checked=sum(len(v["continuous_controls"]) for v in dynamic_rows),
                 moving_edge_node_calls=sum(v["moving_edge_node_calls"] for v in dynamic_rows),
                 individual_root_columns=sum(v["near_individual_columns"] for v in dynamic_rows),
                 sha256=sha256(both).hexdigest(),
                 selected_near=[dict(chord=k[0],first_span=k[1],row=v[0],launch_distance_sq=v[1],long_distance_sq=v[2])
                                for k,v in sorted(chosen.items())])
    static_sweep.atomic_byte_output(args.out/"summary.json",static_sweep.canonical(summary))
    timing=dict(preparation_seconds=begin-started,compute_seconds=monotonic()-begin,
                aggregate_sample_rss_kib=peak,max_worker_rss_kib=max(x["max_worker_rss"] for x in timings))
    static_sweep.atomic_byte_output(args.out/"timing.json",static_sweep.canonical(timing))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("mode",choices=["near","full"])
    p.add_argument("--resume",action="store_true")
    run(p.parse_args())
