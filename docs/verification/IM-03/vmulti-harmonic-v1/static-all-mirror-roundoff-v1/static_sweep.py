"""Certify static closed rings for the horizontal M32/N128 mirrored row pairs."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from hashlib import file_digest, sha256
import json
import math
import multiprocessing as mp
from pathlib import Path
import resource
from time import monotonic

from flint import arb
import numpy as np

import certify_phase as phase
from closed_edge_reuse import Topology
from horizontal_wake import load_inputs
from roundoff_bridge import Q48_SHA
from verified_inverse_bound import binary64_environment

M, N = 32, 128
SIZE = 2*M*N
BUDGET = arb("7.18475e-5")
BATCH = 16
ROOTS = (0, 15, 31, 47, 62, 63)
FIELDS = ("static_l1", "nonrelease_static_l1", "release_static_l1", "round_final_l1", "static_and_final_l1")
SHARED = None


def exact_ball_upper(value):
    rounded = float(value.upper())
    result = math.nextafter(rounded, math.inf)
    if not math.isfinite(result) or result < 0 or not arb(result) >= value:
        raise ValueError("Unresolved row bound")
    return result


def mirror(index):
    return (index // N) * N + N - 1 - index % N


def batches(rows):
    for start in range(0, len(rows), BATCH):
        yield start // BATCH, rows[start:start+BATCH]


def selected_rows(mode):
    if mode == "pilot":
        return [k*N + (63 if k in (47,63) else ROOTS[(k+2*(k//M)) % len(ROOTS)])
                for k in range(2*M)]
    return [k*N+j for k in range(2*M) for j in range(N//2)]


def ideal_reflection(points, faces, mirror_ids):
    def reflected(a,b):
        return all(u.overlaps(v) for u,v in zip(a,(b[0],-b[1],b[2]),strict=True))

    for j, mate in enumerate(mirror_ids):
        if not reflected(points[j], points[mate]):
            raise ValueError("Receiver mirror geometry differs")
        for a,b in zip(faces[j],(faces[mate][1],faces[mate][0],faces[mate][3],faces[mate][2]),strict=True):
            if not reflected(a,b):
                raise ValueError("Oriented reflected closure differs")


def load_shared(repo, archive):
    global SHARED
    binary64_environment()
    with archive.open("rb") as fp:
        if file_digest(fp,"sha256").hexdigest()!=Q48_SHA:
            raise ValueError("Different original Gauss48 matrix")
    raw=np.load(archive,mmap_mode="r",allow_pickle=False)
    if raw.shape!=(SIZE,SIZE) or raw.dtype!=np.complex128:
        raise ValueError("Different archive shape")

    _,closed,strips,points=phase.geometry(M,N)
    perms=np.asarray([mirror(i) for i in range(SIZE)])
    ideal_reflection(points,closed,perms)
    topo=Topology(M,N,closed,strips)
    ref,_=load_inputs(repo)
    _,actual,normal,_,panels=ref.received_context(0,M,N)
    if not np.all(normal==(0,0,1)):
        raise ValueError("Expected horizontal frozen normals")
    releases=np.asarray([ids for ids,_,_ in strips])
    te_mask=np.zeros(SIZE,dtype=bool)
    te_mask[releases]=True
    if not np.array_equal(te_mask,te_mask[perms]):
        raise ValueError("Mirrored column changes ownership")
    SHARED=dict(raw=raw,perms=perms,topo=topo,closed=closed,points=points,ref=ref,
                actual=actual,normal=normal,panels=panels,releases=releases,te_mask=te_mask)


def final_matrix_addition_l1(values):
    # For a finite rounded real output of a single IEEE addition, its exact
    # input sum is in the round-to-nearest cell around that output, irrespective
    # of cancellation. Imaginary plus exactly zero introduces no value error.
    if not np.isfinite(values).all():
        raise ValueError("Nonfinite archived release coefficient")
    nxt=np.nextafter(values,np.inf)
    prev=np.nextafter(values,-np.inf)
    widths=np.maximum(nxt-values,values-prev)
    if not np.isfinite(widths).all():
        raise ValueError("Unbounded rounding cell")
    return sum(arb(float(w)) for w in widths)/2


def project_closed(point, edges):
    return [phase.project(point,a,b).real for a,b in edges]


def first_control(coefficient, point, face):
    independent=sum(phase.project(point,a,b).real for a,b in phase.edges(face))
    if not coefficient.overlaps(independent):
        raise ValueError("Oriented reuse and direct closed ring differ")


def summarize(row, outside, release, closing):
    static=(outside+release).upper()
    return [int(row),*(exact_ball_upper(v) for v in
             (static,outside,release,closing,static+closing))]


def evaluate_chunk(rows):
    start=monotonic()
    d=SHARED
    topo=d["topo"]
    mirror_ids=d["perms"][rows]
    all_ids=np.concatenate((rows,mirror_ids))
    frozen=d["ref"].ring_projection(d["actual"][all_ids],d["normal"][all_ids],d["panels"],0)
    orig=d["raw"][all_ids]
    outside=~d["te_mask"]
    if not np.isfinite(frozen).all():
        raise ValueError("Nonfinite frozen static coefficient")
    if not np.array_equal(frozen[:,outside].view(np.uint64),orig.real[:,outside].view(np.uint64)):
        raise ValueError(f"Frozen static differs from the saved nonrelease columns in {rows}")
    if np.any(orig.imag[:,outside]!=0):
        raise ValueError("Unexpected stored nonrelease imaginary term")
    prep=monotonic()

    result=[]
    for t,(row,mate) in enumerate(zip(rows,mirror_ids,strict=True)):
        exact=project_closed(d["points"][row],topo.edges)
        a_rest,b_rest,a_te,b_te=arb(0),arb(0),arb(0),arb(0)
        ref_t=frozen[t]
        ref_m=frozen[len(rows)+t]
        for j,incidence in enumerate(topo.faces):
            ideal=sum(sign*exact[k] for k,sign in incidence)
            jm=d["perms"][j]
            if j in (row,mate,0,N//2-1,SIZE-1):
                first_control(ideal,d["points"][row],d["closed"][j])
                first_control(ideal,d["points"][mate],d["closed"][jm])
            diff=abs(ideal-arb(float(ref_t[j]))).upper()
            diff_m=abs(ideal-arb(float(ref_m[jm]))).upper()
            if d["te_mask"][j]:
                a_te+=diff
                b_te+=diff_m
            else:
                a_rest+=diff
                b_rest+=diff_m
        orig_te=orig[t,d["releases"]]
        mate_te=orig[len(rows)+t,d["releases"]]
        if not np.isfinite(orig_te.imag).all() or not np.isfinite(mate_te.imag).all():
            raise ValueError("Nonfinite imaginary output of the frozen assembly")
        a_final=final_matrix_addition_l1(orig_te.real)
        b_final=final_matrix_addition_l1(mate_te.real)
        result.append([summarize(row,a_rest,a_te,a_final),summarize(mate,b_rest,b_te,b_final)])
    return result,dict(wall=monotonic()-start,frozen=prep-start,
                       worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def valid_receipt(receipt, rows):
    if not isinstance(receipt,list) or len(receipt)!=len(rows):
        raise ValueError("Incomplete chunk")
    for pair,i in zip(receipt,rows,strict=True):
        if not isinstance(pair,list) or len(pair)!=2:
            raise ValueError("Missing a mirrored bound")
        for result,j in zip(pair,(i,mirror(i)),strict=True):
            if not isinstance(result,list) or len(result)!=1+len(FIELDS) or result[0]!=j:
                raise ValueError("Mismatched static receipt owner")
            if any(type(v) is not float or not math.isfinite(v) or v<0 for v in result[1:]):
                raise ValueError("Bad row bound field")
            static,nonrelease,release,final,combined=result[1:]
            if static < max(nonrelease,release) or combined < max(static,final):
                raise ValueError("Receipt lost a component")


def canonical(data):
    return (json.dumps(data,separators=(",",":"),allow_nan=False)+"\n").encode()


def atomic_byte_output(path, raw):
    pending=path.with_suffix(path.suffix+".temporary")
    pending.write_bytes(raw)
    pending.replace(path)


def aggregate(receipts):
    pairs=[row for rid in sorted(receipts) for row in receipts[rid]]
    all_rows=[record for pair in pairs for record in pair]
    if len({v[0] for v in all_rows})!=len(all_rows):
        raise ValueError("Duplicated static row")
    top={}
    for k,name in enumerate(FIELDS,start=1):
        sides=(max((p[0] for p in pairs),key=lambda p:p[k]),
               max((p[1] for p in pairs),key=lambda p:p[k]))
        top[name]=dict(representative=[sides[0][0],sides[0][k]],mirror=[sides[1][0],sides[1][k]])
    combined=max(x[-1] for x in all_rows)
    residual=(BUDGET-arb(combined)).lower()
    if not residual>0:
        raise ValueError("Static and final addition consume the whole sufficient budget")
    return pairs,dict(representative_rows=len(pairs),original_rows=len(all_rows),
        static_coefficients_including_mirrored_rows=len(all_rows)*SIZE,
        stored_nonrelease_value_checks=len(all_rows)*(SIZE-2*N),
        release_coefficient_static_and_final_enclosures=len(all_rows)*2*N,
        exact_geometry_edges_per_representative_row=len(SHARED["topo"].edges),
        maxima=top,remaining_uniform_dynamic_row_l1_lower=str(residual))


def sample_process_rss():
    total=0
    for owner in [mp.current_process().pid]+[p.pid for p in mp.active_children()]:
        try:
            data=Path(f"/proc/{owner}/status").read_text()
        except FileNotFoundError:
            continue
        line=next((r for r in data.splitlines() if r.startswith("VmRSS:")),None)
        if line:
            total+=int(line.split()[1])
    return total


def main(args):
    start=monotonic()
    load_shared(args.repo,args.archive)
    initialized=monotonic()
    ids=selected_rows(args.mode)
    tasks=dict(batches(ids))
    args.out.mkdir(parents=True,exist_ok=True)
    if args.mode=="pilot" and args.resume:
        raise ValueError("A timed pilot always recalculates each row")
    ticket=dict(code_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                repo_inputs={k:sha256(Path(v).read_bytes()).hexdigest()
                            for k,v in {
                                "closed_topology":__import__("closed_edge_reuse").__file__,
                                "independent_geometry":phase.__file__,
                                "frozen_static":args.repo/"docs/verification/IM-03/vmulti-harmonic-v1/reference.py",
                            }.items()},
                raw_matrix_sha256=Q48_SHA, mode=args.mode, rows=ids, batch=BATCH)
    ticket_path=args.out/"ticket.json"
    if ticket_path.exists():
        if not args.resume or ticket_path.read_bytes()!=canonical(ticket):
            raise ValueError("Output already exists or proof input changed")
    else:
        atomic_byte_output(ticket_path,canonical(ticket))

    receipts={}
    work={}
    for i,rows in tasks.items():
        path=args.out/f"chunk-{i:03}.json"
        if args.resume and path.exists():
            r=json.loads(path.read_bytes())
            if sha256(canonical(r["pairs"])).hexdigest()!=r["pairs_sha256"]:
                raise ValueError("Corrupted completed chunk")
            valid_receipt(r["pairs"],rows)
            receipts[i]=r["pairs"]
            work[i]=r["timing"]
    started=monotonic()
    rss=sample_process_rss()
    with ProcessPoolExecutor(max_workers=args.processes,mp_context=mp.get_context("fork")) as pool:
        futures={pool.submit(evaluate_chunk,rows):i for i,rows in tasks.items() if i not in receipts}
        for completed in as_completed(futures):
            i=futures[completed]
            pairs,timing=completed.result()
            valid_receipt(pairs,tasks[i])
            receipts[i]=pairs
            work[i]=timing
            rss=max(rss,sample_process_rss())
            atomic_byte_output(args.out/f"chunk-{i:03}.json",canonical(dict(
                pairs=pairs,pairs_sha256=sha256(canonical(pairs)).hexdigest(),timing=timing)))
            print(f"static {args.mode} processes={args.processes} chunks={len(receipts)}/{len(tasks)}",flush=True)
    end=monotonic()
    if len(receipts)!=len(tasks):
        raise ValueError("Incomplete static sweep")
    pairs,report=aggregate(receipts)
    numeric=canonical(pairs)
    report.update(rows_sha256=sha256(numeric).hexdigest(),saved_archive_sha256=Q48_SHA)
    atomic_byte_output(args.out/"numeric.json",numeric)
    atomic_byte_output(args.out/"summary.json",canonical(report))
    atomic_byte_output(args.out/"timing.json",canonical(dict(
        processes=args.processes,setup_seconds=initialized-start,
        compute_seconds=end-started,finished_seconds=end-start,
        fork_worker_max_rss_kib=max(w["worker_peak_rss_kib"] for w in work.values()),
        aggregate_sample_rss_kib=rss,worker_batch_seconds=sum(w["wall"] for w in work.values()),
        worker_frozen_seconds=sum(w["frozen"] for w in work.values()))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--mode",choices=["pilot","full"],required=True)
    p.add_argument("--processes",type=int,choices=range(1,5),required=True)
    p.add_argument("--resume",action="store_true")
    main(p.parse_args())
