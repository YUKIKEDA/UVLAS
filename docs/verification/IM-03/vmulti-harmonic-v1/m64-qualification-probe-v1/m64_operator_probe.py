"""Sample only selected M64 static and dynamic proof batches."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import arb

import adaptive_batch
import adaptive_dynamic
import static_sweep
from inverse_probe import M64_SHA


def control(rows):
    start=monotonic()
    static,st=static_sweep.evaluate_chunk(rows)
    middle=monotonic()
    dynamic,dt=adaptive_batch.compute(rows)
    return static,dynamic,dict(static=middle-start,dynamic=monotonic()-middle,
                              max_rss_kib=max(st["worker_peak_rss_kib"],dt["worker_peak_rss_kib"]))


def main(repo,archive):
    start=monotonic()
    static_sweep.M=64
    static_sweep.SIZE=16384
    static_sweep.Q48_SHA=M64_SHA
    adaptive_dynamic.M=64
    static_sweep.load_shared(repo,archive)
    data=static_sweep.SHARED
    adaptive_dynamic.verify_mirror(data["points"],data["topo"].release)
    diagnostic=arb("1e-6")
    adaptive_batch.CONTEXT=(data,diagnostic)
    adaptive_batch.CONTROL_ROWS=(8064,8127,16256,16319)
    centers=((63,0),(63,48),(127,0),(127,48))
    grouped=[[chord*128+j for j in range(offset,offset+16)] for chord,offset in centers]
    init=monotonic()
    pairs=[]
    dynamic_all=[]
    times=[]
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as exec:
        for static,dynamic,timing in exec.map(control,grouped):
            pairs.extend(static)
            dynamic_all.extend(dynamic)
            times.append(timing)
    static={r[0]:arb(r[1]) for p in pairs for r in p}
    dynamic_bound={ident:arb(r["dynamic_plus_addition_l1_upper"][side]).upper()
                   for r in dynamic_all for side,ident in enumerate((r["row"],r["mirror"]))}
    if set(static)!=set(dynamic_bound) or len(static)!=128:
        raise ValueError("Missing sample row correspondence")
    full={i:(static[i]+dynamic_bound[i]).upper() for i in static}
    worst=max(full,key=full.get)
    worst_static=max(static,key=static.get)
    worst_dynamic=max(dynamic_bound,key=dynamic_bound.get)
    print(json.dumps(dict(scope="64 M64 representative rows only",
                          sampled_chord_span_centers=centers,statics=128*16384,
                          dynamics=128*256,
                          worst_static=[worst_static,str(static[worst_static])],
                          worst_dynamic=[worst_dynamic,str(dynamic_bound[worst_dynamic])],
                          worst_combined=[worst,str(full[worst])],
                          individual_near_columns=sum(r["near_individual_columns"] for r in dynamic_all),
                          moving_edge_node_calls=sum(r["moving_edge_node_calls"] for r in dynamic_all),
                          static_worker_seconds=sum(v["static"] for v in times),
                          dynamic_worker_seconds=sum(v["dynamic"] for v in times),
                          worker_peak_rss_kib=max(v["max_rss_kib"] for v in times),
                          setup_seconds=init-start,parallel_proof_seconds=monotonic()-init,
                          total_seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    a=p.parse_args()
    main(a.repo,a.archive)
