"""Create one resumable representative-row archive for the 5-degree chord grid."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

import numpy as np

import assemble_positive as assembly
import dihedral_wake
import static_sweep

M,N=64,128
SIZE=2*M*N
BLOCK=64
REPRESENTATIVES=np.array([i for i in range(SIZE) if i%N<N//2])
PERMUTATION=np.arange(SIZE)//N*N+N-1-np.arange(SIZE)%N


class MirrorRows:
    def __init__(self,half,m,n):
        self.half=half
        count=2*m*n
        self.mirror=np.arange(count)//n*n+n-1-np.arange(count)%n
        self.position=np.empty(count,dtype=np.int64)
        left=np.array([i for i in range(count) if i%n<n//2])
        self.position[left]=self.position[self.mirror[left]]=np.arange(left.size)
        self.reflected=np.arange(count)%n>=n//2
        if half.shape!=(count//2,count) or half.dtype!=np.complex128:
            raise ValueError("Representative archive must retain all original columns")

    def __getitem__(self,ids):
        v=np.array(self.half[self.position[ids]],copy=True)
        r=self.reflected[ids]
        v[r]=v[r][:,self.mirror]
        return v


def bytes_digest(values):
    return sha256(np.asarray(values,dtype="<c16").tobytes()).hexdigest()


def controls(ref,wings,q,normal,panels,knots,te,view,ids):
    rows=[]
    for order,n in ((24,2),(48,4)):
        part=ref.subdivide(knots,n)
        actual=ref.additive_wake(q[ids],normal[ids],wings,0.,part,order)
        paired=dihedral_wake.reduced_wake(ref)(q[ids],normal[ids],wings,0.,part,order)
        wrong=dihedral_wake.reduced_wake(ref,reverse_terminal=True)(q[ids],normal[ids],wings,0.,part,order)
        target=ref.ring_projection(q[ids],normal[ids],panels,0.).astype(np.complex128)
        target[:,te]+=actual
        scale=np.linalg.norm(target,axis=1)
        original=np.linalg.norm(target-view,axis=1)/scale
        direct=float(np.max(np.linalg.norm(paired-actual,axis=1)/scale))
        mutation=float(np.min(np.linalg.norm(wrong-actual,axis=1)/scale))
        if not direct<1e-9 or not mutation>1e-10 or not np.max(original)<1e-9:
            raise ValueError("Original or reflected direct receiver control failed")
        rows.append(dict(order=order,original_vs_stored_max=float(np.max(original)),
                         independently_paired_vs_closed_relative=direct,terminal_reversal_min=mutation))
    return rows


def rows_job(start,stop):
    return assembly.form(REPRESENTATIVES[start:stop])


def main(repo,out):
    assembly.M,assembly.N,assembly.SIZE,assembly.CORE=M,N,SIZE,0.
    assembly.prepare(repo,5)
    ref,wings,q,normal,_,panels,knots,te=assembly.STATE
    out.mkdir(parents=True,exist_ok=True)
    file=out/"q-half-48.npy"
    if file.exists():
        raise ValueError("Representative archive is already finalized")
    pending=out/"q-half-48.pending.npy"
    recipe=dict(case=[5,M,N],core_m=0.,rows=SIZE,stored_rows=SIZE//2,physical_columns=SIZE,
                layout="mirror-first-half-span-all-original-columns",block_rows=BLOCK,
                archive_source_sha256=assembly.checksum(Path(__file__)))
    rest=out/"archive-ticket.json"
    cached=rest.exists()
    if cached:
        if json.loads(rest.read_bytes())!=recipe or not pending.exists():
            raise ValueError("Representative archive cannot resume from a different owner")
        raw=np.load(pending,mmap_mode="r+",allow_pickle=False)
        MirrorRows(raw,M,N)
    else:
        if pending.exists():
            raise ValueError("Pending representative archive lacks its owner")
        raw=np.lib.format.open_memmap(pending,mode="w+",dtype=np.complex128,shape=(SIZE//2,SIZE))
        static_sweep.atomic_byte_output(rest,static_sweep.canonical(recipe))
    all_blocks=list(range(0,SIZE//2,BLOCK))
    existing={}
    for i in all_blocks:
        path=out/f"stored-{i:05}.json"
        if path.exists():
            payload=json.loads(path.read_bytes())
            if payload["begin"]!=i or payload["count"]!=BLOCK or payload["sha256"]!=bytes_digest(raw[i:i+BLOCK]):
                raise ValueError("Incomplete or corrupt original representative archive block")
            existing[i]=payload
    wanted=[i for i in all_blocks if i not in existing]
    start=monotonic()
    peak=static_sweep.sample_process_rss()
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as pool:
        blocks=iter(wanted)
        running={}
        def submit():
            i=next(blocks,None)
            if i is not None:
                running[pool.submit(rows_job,i,i+BLOCK)]=i
        for _ in range(4):
            submit()
        while running:
            ready,_=wait(running,return_when=FIRST_COMPLETED,timeout=5)
            peak=max(peak,static_sweep.sample_process_rss())
            if peak>6*1024**2 or monotonic()-start>1800:
                raise ValueError("Representative archive resource limit")
            for task in ready:
                i=running.pop(task)
                v,work,rss=task.result()
                if v.shape!=(BLOCK,SIZE) or not np.isfinite(v).all():
                    raise ValueError("Incomplete representative row block")
                raw[i:i+BLOCK]=v
                raw.flush()
                saved=dict(begin=i,count=BLOCK,sha256=bytes_digest(v),worker_seconds=work,
                           worker_rss_kib=rss)
                static_sweep.atomic_byte_output(out/f"stored-{i:05}.json",static_sweep.canonical(saved))
                existing[i]=saved
                print(f"representative archive {len(existing)}/{len(all_blocks)} blocks",flush=True)
                submit()
    if len(existing)!=len(all_blocks):
        raise ValueError("Missing original representative archive block")
    direct=np.array([0,1951,8076,8192,12191,16261])
    actual=np.r_[direct,PERMUTATION[direct]]
    negative=controls(ref,wings,q,normal,panels,knots,te,MirrorRows(raw,M,N)[actual],actual)
    raw.flush()
    del raw
    file_digest=assembly.checksum(pending)
    report=dict(**recipe,raw_sha256=file_digest,bytes=pending.stat().st_size,
                representative_release_columns=len(te),independently_checked_rows=actual.tolist(),
                independent_controls=negative,aggregate_sample_rss_kib=peak,
                elapsed_seconds=monotonic()-start,worker_rss_kib=max(r["worker_rss_kib"] for r in existing.values()))
    pending.replace(file)
    static_sweep.atomic_byte_output(out/"archive.json",static_sweep.canonical(report))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    a=p.parse_args()
    main(a.repo,a.out)
