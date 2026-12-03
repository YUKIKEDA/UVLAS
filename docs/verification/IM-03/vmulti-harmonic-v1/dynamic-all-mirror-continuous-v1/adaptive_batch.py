"""Run proof-controlled dynamic quadrature on mirrored static-proof batches."""
import argparse
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
import resource
from time import monotonic

from flint import arb
import numpy as np

import adaptive_dynamic as dynamic
import static_sweep as static_proof

CONTEXT=None
CONTROL_ROWS=(0,4095,4096,6079,7845,8064,8127)
MAX_AGGREGATE_KIB=4*1024**2
MAX_FULL_SECONDS=900


def pilot_rows():
    # Four full static-proof batches near a wing root or outboard trailing edge.
    return [line*128+j for line,start in ((0,48),(31,48),(62,0),(63,0))
            for j in range(start,start+16)]


def compute(rows):
    start=monotonic()
    data,remaining=CONTEXT
    strips=data["topo"].release
    ids=np.concatenate((rows,data["perms"][rows]))
    frozen=data["ref"].ring_projection(data["actual"][ids],data["normal"][ids],data["panels"],0)
    saved=data["raw"][ids]
    outside=~data["te_mask"]
    if not np.array_equal(frozen[:,outside].view(np.uint64),saved.real[:,outside].view(np.uint64)):
        raise ValueError("Frozen static parent is different")
    leaves=data["releases"]
    reflected_columns=data["perms"][leaves]
    records=[]
    timing=[]
    for i,row in enumerate(rows):
        cols=np.stack((frozen[i,leaves],frozen[len(rows)+i,reflected_columns]))
        st=np.stack((saved[i,leaves],saved[len(rows)+i,reflected_columns]))
        checked=row in CONTROL_ROWS or row in (rows[0],rows[-1])
        value=dynamic.evaluate(row,data["points"],strips,cols,st,remaining,check=checked)
        timing.append({key:value.pop(key) for key in list(value) if key.endswith("_seconds")})
        # JSON object keys sort canonically across first evaluation and replay.
        for key in ("age_panels_by_order","continuous_controls"):
            value[key]={str(k):v for k,v in value[key].items()}
        records.append(value)
    return records,dict(elapsed_seconds=monotonic()-start,
                        worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                        **{key:sum(v[key] for v in timing) for key in timing[0]})


def validate(records,rows,remaining):
    if [r["row"] for r in records]!=rows:
        raise ValueError("Dynamic receipt does not cover its rows")
    for r in records:
        if r["mirror"]!=dynamic.mirror(r["row"]):
            raise ValueError("Different mirrored recipient in dynamic receipt")
        if (r["near_individual_columns"]+r["near_box_columns"]!=256
                or r["moving_edge_node_calls"]<=0):
            raise ValueError("Unresolved wake column ownership or no moving nodes")
        if len(r["dynamic_plus_addition_l1_upper"])!=2:
            raise ValueError("Missing dynamic bound")
        for b in r["dynamic_plus_addition_l1_upper"]:
            value=arb(b)
            if not value.is_finite() or not 0<=value.lower()<=value.upper()<=remaining:
                raise ValueError("Dynamic acceptance exceeds its allowance")


def summarize(receipts,remaining):
    all_records=[r for k in sorted(receipts) for r in receipts[k]]
    sides=[]
    for side in range(2):
        top=max(all_records,key=lambda r:arb(r["dynamic_plus_addition_l1_upper"][side]).upper())
        sides.append([top["row"] if side==0 else top["mirror"],
                      top["dynamic_plus_addition_l1_upper"][side]])
    total_nodes=sum(r["moving_edge_node_calls"] for r in all_records)
    hist=Counter()
    for r in all_records:
        hist.update(r["age_panels_by_order"])
    summary=dict(representative_rows=len(all_records),original_rows=2*len(all_records),
                 exact_all_release_coefficients_checked=2*256*len(all_records),
                 individual_near_columns=sum(r["near_individual_columns"] for r in all_records),
                 moving_edge_node_calls=total_nodes,
                 panels_by_order=dict(hist),
                 max_dynamic_plus_addition_l1_upper=sides,
                 available_dynamic_plus_addition_l1=str(remaining),
                 independent_direct_continuous_coefficients=sum(len(r["continuous_controls"]) for r in all_records),
                 dynamic_numeric_sha256=sha256(static_proof.canonical(all_records)).hexdigest())
    return all_records,summary


def main(args):
    global CONTEXT
    start=monotonic()
    static_proof.load_shared(args.repo,args.archive)
    data=static_proof.SHARED
    dynamic.verify_mirror(data["points"],data["topo"].release)
    allowance=dynamic.allowance(args.repo)
    CONTEXT=(data,allowance)
    ids=pilot_rows() if args.mode=="pilot" else static_proof.selected_rows("full")
    tasks=dict(static_proof.batches(ids))
    args.out.mkdir(parents=True,exist_ok=True)
    ticket=dict(mode=args.mode,rows=ids,archive_sha256=dynamic.Q48_SHA,
                kernel_sha256=sha256(Path(dynamic.__file__).read_bytes()).hexdigest(),
                driver_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                static_roundoff_sha256=sha256((args.repo/dynamic.BASE/
                    "static-all-mirror-roundoff-v1/full-summary.json").read_bytes()).hexdigest())
    ticket_path=args.out/"ticket.json"
    if ticket_path.exists():
        if not args.resume or ticket_path.read_bytes()!=static_proof.canonical(ticket):
            raise ValueError("Completed output or dynamic proof inputs changed")
    else:
        static_proof.atomic_byte_output(ticket_path,static_proof.canonical(ticket))
    receipts={}
    times={}
    if args.resume:
        for k,rows in tasks.items():
            path=args.out/f"chunk-{k:03}.json"
            if path.exists():
                r=json.loads(path.read_bytes())
                record=r["records"]
                if sha256(static_proof.canonical(record)).hexdigest()!=r["sha256"]:
                    raise ValueError("Corrupted dynamic receipt")
                validate(record,rows,allowance)
                receipts[k]=record
                times[k]=r["timing"]
    at=monotonic()
    rss=static_proof.sample_process_rss()
    with ProcessPoolExecutor(max_workers=args.processes,mp_context=mp.get_context("fork")) as pool:
        todo=iter((k,rows) for k,rows in tasks.items() if k not in receipts)
        scheduled={}

        def submit_more():
            try:
                k,rows=next(todo)
            except StopIteration:
                return
            scheduled[pool.submit(compute,rows)]=k

        for _ in range(args.processes):
            submit_more()
        while scheduled:
            complete,_=wait(scheduled,return_when=FIRST_COMPLETED,timeout=5)
            rss=max(rss,static_proof.sample_process_rss())
            if rss>MAX_AGGREGATE_KIB or (args.mode=="full" and monotonic()-at>MAX_FULL_SECONDS):
                raise ValueError(f"Dynamic resource budget exceeded (peak RSS sample {rss} KiB)")
            for task in complete:
                k=scheduled.pop(task)
                record,timing=task.result()
                validate(record,tasks[k],allowance)
                receipts[k]=record
                times[k]=timing
                out=dict(records=record,sha256=sha256(static_proof.canonical(record)).hexdigest(),timing=timing)
                static_proof.atomic_byte_output(args.out/f"chunk-{k:03}.json",static_proof.canonical(out))
                print(f"dynamic {args.mode} completed {len(receipts)}/{len(tasks)}",flush=True)
                submit_more()
    now=monotonic()
    if len(receipts)!=len(tasks):
        raise ValueError("Incomplete dynamic run")
    records,summary=summarize(receipts,allowance)
    static_proof.atomic_byte_output(args.out/"numeric.json",static_proof.canonical(records))
    static_proof.atomic_byte_output(args.out/"summary.json",static_proof.canonical(summary))
    timing=dict(setup_seconds=at-start,compute_seconds=now-at,total_seconds=now-start,
                aggregate_sample_rss_kib=rss,
                max_worker_rss_kib=max(v["worker_peak_rss_kib"] for v in times.values()),
                sum_scheduling_seconds=sum(v["scheduling_seconds"] for v in times.values()),
                sum_interval_evaluation_seconds=sum(v["interval_evaluation_seconds"] for v in times.values()))
    static_proof.atomic_byte_output(args.out/"timing.json",static_proof.canonical(timing))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--mode",choices=["pilot","full"],required=True)
    p.add_argument("--processes",type=int,choices=range(1,5),required=True)
    p.add_argument("--resume",action="store_true")
    main(p.parse_args())
