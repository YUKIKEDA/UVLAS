"""Assemble and archive same-grid positive-core quadrature independently."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import file_digest
import json
import multiprocessing as mp
from pathlib import Path
import resource
from time import monotonic

import numpy as np

import dihedral_wake
import static_sweep

M,N=32,128
SIZE=2*M*N
CORE=1e-5
ROWS=(0,1983,3756,4095,4096,6079,7845,8064,8127)
BLOCK=64
STATE=None
IDEAL_SHA="5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be"


def checksum(path):
    with path.open("rb") as f:
        return file_digest(f,"sha256").hexdigest()


def prepare(repo,angle):
    global STATE
    driver=dihedral_wake.load_driver(repo)
    ref,_=driver.load_inputs(repo)
    wings,q,normals,rhs,panels=ref.received_context(angle,M,N)
    ages=ref.age_partition(q,wings)
    te=np.r_[(M-1)*N:M*N,(2*M-1)*N:2*M*N]
    STATE=ref,wings,q,normals,rhs,panels,ages,te


def form(rows):
    ref,wings,q,normals,_,panels,ages,te=STATE
    start=monotonic()
    static=ref.ring_projection(q[rows],normals[rows],panels,CORE).astype(np.complex128)
    reduced=dihedral_wake.reduced_wake(ref)
    update=reduced(q[rows],normals[rows],wings,CORE,ref.subdivide(ages,4),48)
    if update.shape!=(len(static),len(te)):
        raise ValueError("Unresolved positive wake owners")
    static[:,te]+=update
    if not np.isfinite(static).all():
        raise ValueError("Unresolved positive-core coefficient")
    return static,monotonic()-start,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss


def check_probe(out,ideal):
    ref,wings,q,normals,_,panels,ages,te=STATE
    start=monotonic()
    rows=np.array(ROWS)
    actual,method,rss=form(rows)
    coarse_diff=[]
    direct=[]
    for order,pieces in ((24,2),(48,4)):
        p=ref.subdivide(ages,pieces)
        wake_direct=ref.additive_wake(q[rows],normals[rows],wings,CORE,p,order)
        closed=ref.ring_projection(q[rows],normals[rows],panels,CORE).astype(np.complex128)
        closed[:,te]+=wake_direct
        paired=ref.ring_projection(q[rows],normals[rows],panels,CORE).astype(np.complex128)
        paired[:,te]+=dihedral_wake.reduced_wake(ref)(q[rows],normals[rows],wings,CORE,p,order)
        delta=float(np.max(np.linalg.norm(closed-paired,axis=1)/np.linalg.norm(closed,axis=1)))
        if delta>=1e-9:
            raise ValueError("Independent positive direct rows mismatch")
        direct.append(delta)
        coarse_diff.append(float(np.max(np.linalg.norm(closed-actual,axis=1)/np.linalg.norm(actual,axis=1))))
    diff=np.abs(actual-ideal[rows])
    vals=dict(mode="probe",rows=list(ROWS),core_m=CORE,compact_rows_sha256="",
              same_core_direct_row_relative=direct,relative_other_rule_diagnostic=coarse_diff,
              sampled_max_inf_difference=float(np.max(diff.sum(axis=1))),
              sampled_max_single_difference=float(np.max(diff)),
              component_row_argmax=int(rows[int(np.argmax(diff.sum(axis=1)))]),
              positive_paired_seconds=method,elapsed_seconds=monotonic()-start,
              peak_rss_kib=max(rss,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    file=out/"q-positive-sample.npy"
    with file.open("xb") as f:
        np.save(f,actual,allow_pickle=False)
    vals["compact_rows_sha256"]=checksum(file)
    return vals


def full(out,previous):
    start=monotonic()
    p=out/"q-positive-48.npy"
    pending=p.with_suffix(".pending.npy")
    if p.exists() or pending.exists():
        raise ValueError("Positive matrix output already exists")
    raw=np.lib.format.open_memmap(pending,mode="w+",dtype=np.complex128,shape=(SIZE,SIZE))
    jobs=iter((i,min(i+BLOCK,SIZE)) for i in range(0,SIZE,BLOCK))
    count=0
    peak_rss=static_sweep.sample_process_rss()
    worker_peak=0
    total_worker=0.
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as pool:
        active={}

        def assign():
            try:
                a,b=next(jobs)
            except StopIteration:
                return
            active[pool.submit(form,slice(a,b))]=(a,b)

        for _ in range(4):
            assign()
        while active:
            done,_=wait(active,timeout=5,return_when=FIRST_COMPLETED)
            peak_rss=max(peak_rss,static_sweep.sample_process_rss())
            if peak_rss>6*1024**2 or monotonic()-start>1000:
                raise ValueError("Positive assembly resource limit")
            for f in done:
                a,b=active.pop(f)
                q_elapsed,time_,rss=f.result()
                if q_elapsed.shape!=(b-a,SIZE):
                    raise ValueError("Lost positive matrix block")
                raw[a:b]=q_elapsed
                count+=b-a
                worker_peak=max(rss,worker_peak)
                total_worker+=time_
                print(f"positive Q48: {count}/{SIZE} rows complete",flush=True,file=__import__("sys").stderr)
                assign()
    if count!=SIZE:
        raise ValueError("Incomplete positive original row archive")
    checked=np.load(previous,allow_pickle=False,mmap_mode="r")
    sampled=raw[np.asarray(ROWS)]
    if not np.array_equal(sampled.view(np.uint64),checked.view(np.uint64)):
        raise ValueError("Full positive batches differ from the sample bits")
    raw.flush()
    del raw
    tag=checksum(pending)
    pending.replace(p)
    return dict(mode="full",rows=count,core_m=CORE,raw_sha256=tag,bytes=p.stat().st_size,
                original_batch=BLOCK,elapsed_seconds=monotonic()-start,
                sum_work_seconds=total_worker,aggregate_sample_rss_kib=peak_rss,
                worker_peak_rss_kib=worker_peak)


if __name__=="__main__":
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("repo",type=Path)
    a.add_argument("output",type=Path)
    a.add_argument("ideal",type=Path)
    a.add_argument("mode",choices=("probe","full"))
    a.add_argument("--angle",type=int,choices=(0,5),default=0)
    arg=a.parse_args()
    arg.output.mkdir(parents=True,exist_ok=True)
    prepare(arg.repo,arg.angle)
    if arg.mode=="probe":
        if checksum(arg.ideal)!=IDEAL_SHA or arg.angle!=0:
            raise ValueError("Archived ideal probe requires identical horizontal geometry")
        score=check_probe(arg.output,np.load(arg.ideal,allow_pickle=False,mmap_mode="r"))
    else:
        score=full(arg.output,arg.output/"q-positive-sample.npy")
    score["angle"]=arg.angle
    print(json.dumps(score,indent=2))
