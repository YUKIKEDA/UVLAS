"""M16: use the shared static, adaptive-age, and segmented inverse proof implementations."""
import argparse
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import arb

import adaptive_batch
import adaptive_dynamic
import check_frozen_shape
import dual_phase
import m64_operator_sweep
import m64_split_inverse
import static_sweep

M,N=16,128
SIZE=2*M*N
TARGET=arb("1e-6")
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")


def read(path):
    return json.loads(path.read_bytes())


def capture_identity(root):
    record=read(root/"capture-full.json")
    if (record["rows"]!=SIZE or record["load_complex_count"]!=16
            or not record["all_archived_load_bits_equal"] or not record["frozen_rhs_and_rule_checks_equal"]):
        raise ValueError("M16 proof requires the entire original frozen calculation")
    return record["matrix_sha256"]


def all_representatives():
    return [k*N+j for k in range(2*M) for j in range(N//2)]


def pilot_representatives():
    return [k*N+j for k,first in ((15,0),(15,48),(31,0),(31,48))
            for j in range(first,first+16)]


def load(repo,archive,digest):
    static_sweep.M=M
    static_sweep.SIZE=SIZE
    static_sweep.Q48_SHA=digest
    adaptive_dynamic.M=M
    static_sweep.load_shared(repo,archive)
    data=static_sweep.SHARED
    adaptive_dynamic.verify_mirror(data["points"],data["topo"].release)
    adaptive_batch.CONTEXT=(data,TARGET)
    adaptive_batch.CONTROL_ROWS=(1920,1983,3968,4031)
    return data


def sampled(args,sha):
    start=monotonic()
    load(args.repo,args.matrix,sha)
    rows=pilot_representatives() if args.mode=="probe" else all_representatives()
    tasks=dict(static_sweep.batches(rows))
    args.out.mkdir(parents=True,exist_ok=True)
    ticket=dict(archive_sha256=sha,mode=args.mode,rows=rows,
                script_sha256=sha256(Path(__file__).read_bytes()).hexdigest(),
                inherited_operator_sha256=sha256(Path(m64_operator_sweep.__file__).read_bytes()).hexdigest(),
                age_sha256=sha256(Path(adaptive_dynamic.__file__).read_bytes()).hexdigest(),
                frozen_static_sha256=sha256(Path(static_sweep.__file__).read_bytes()).hexdigest())
    ticket_path=args.out/"ticket.json"
    if ticket_path.exists():
        if not args.resume or ticket_path.read_bytes()!=static_sweep.canonical(ticket):
            raise ValueError("Different M16 output owner or source")
    else:
        static_sweep.atomic_byte_output(ticket_path,static_sweep.canonical(ticket))
    receipts={}
    times=[]
    if args.resume:
        for num,expected in tasks.items():
            p=args.out/f"chunk-{num:03}.json"
            if p.exists():
                r=read(p)
                if sha256(static_sweep.canonical(r["record"])).hexdigest()!=r["sha256"]:
                    raise ValueError("Bad M16 operator receipt")
                m64_operator_sweep.validate(r["record"],expected)
                receipts[num]=r["record"]
                times.append(r["timing"])
    at=monotonic()
    rss=static_sweep.sample_process_rss()
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as pool:
        todo=iter((i,r) for i,r in tasks.items() if i not in receipts)
        pending={}
        def more():
            try:
                i,r=next(todo)
            except StopIteration:
                return
            pending[pool.submit(m64_operator_sweep.worker,r)]=i

        for _ in range(4):
            more()
        while pending:
            ready,_=wait(pending,timeout=5,return_when=FIRST_COMPLETED)
            rss=max(rss,static_sweep.sample_process_rss())
            if rss>4*1024**2 or monotonic()-at>900:
                raise ValueError("M16 resource budget exceeded")
            for f in ready:
                index=pending.pop(f)
                value,timing=f.result()
                m64_operator_sweep.validate(value,tasks[index])
                r=dict(record=value,timing=timing,sha256=sha256(static_sweep.canonical(value)).hexdigest())
                static_sweep.atomic_byte_output(args.out/f"chunk-{index:03}.json",static_sweep.canonical(r))
                receipts[index]=value
                times.append(timing)
                print(f"M16 {args.mode} complete={len(receipts)}/{len(tasks)}",flush=True)
                more()
    if len(receipts)!=len(tasks):
        raise ValueError("Incomplete M16 operator proof")
    static=[p for i in sorted(receipts) for p in receipts[i]["static"]]
    dynamic=[p for i in sorted(receipts) for p in receipts[i]["dynamic"]]
    values=static_sweep.canonical(dict(static=static,dynamic=dynamic))
    static_sweep.atomic_byte_output(args.out/"numeric.json",values)
    max_row=(arb(0),None)
    for pair,d in zip(static,dynamic,strict=True):
        for side,v in enumerate(pair):
            total=(arb(v[1])+arb(d["dynamic_plus_addition_l1_upper"][side]).upper()).upper()
            if total>max_row[0]:
                max_row=(total,v[0])
    summary=dict(mode=args.mode,representative=len(static),original_rows=2*len(static),
                 exact_static=2*len(static)*SIZE,dynamic_coefficients=2*len(static)*256,
                 combined_max=[max_row[1],str(max_row[0])],
                 independent_continuous_checks=sum(len(p["continuous_controls"]) for p in dynamic),
                 individual_root_columns=sum(p["near_individual_columns"] for p in dynamic),
                 moving_nodes=sum(p["moving_edge_node_calls"] for p in dynamic),
                 numeric_sha256=sha256(values).hexdigest())
    timing=dict(prep_seconds=at-start,compute_seconds=monotonic()-at,aggregate_sample_rss_kib=rss,
                worker_peak_rss_kib=max(t["max_worker_rss"] for t in times))
    static_sweep.atomic_byte_output(args.out/"summary.json",static_sweep.canonical(summary))
    static_sweep.atomic_byte_output(args.out/"timing.json",static_sweep.canonical(timing))


def auxiliary(args,sha):
    if args.mode=="shape":
        check_frozen_shape.M=M
        check_frozen_shape.Q48_SHA=sha
        check_frozen_shape.main(args.repo,args.matrix)
        return
    data=load(args.repo,args.matrix,sha)
    if args.mode=="residual":
        result=dual_phase.large(args.matrix,args.repo/BASE/"horizontal-span-extension-v1/d0-m16-n128.json")
        result["archive_matrix_sha256"]=sha
        print(json.dumps(result,indent=2))
    else:
        rows=all_representatives()
        mirror=[static_sweep.mirror(i) for i in rows]
        m64_split_inverse.M64_SHA=sha
        # Existing parity projection expects integer array indexing.
        import numpy as np
        result=m64_split_inverse.certify(data["raw"],np.asarray(rows),np.asarray(mirror),
                                          1 if args.mode=="even" else -1)
        print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("matrix",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("mode",choices=["probe","full","even","odd","shape","residual"])
    p.add_argument("--resume",action="store_true")
    args=p.parse_args()
    digest=capture_identity(args.matrix.parent.parent)
    if args.mode in ("probe","full"):
        sampled(args,digest)
    else:
        auxiliary(args,digest)
