"""Capture Gauss48 from the unmodified M16 predecessor assembly."""
import argparse
from hashlib import file_digest,sha256
import json
from pathlib import Path
import resource
import sys
from time import monotonic

import numpy as np

import horizontal_wake
import refine_grid as grid


class EndOfProbe(Exception):
    pass


def main(repo,out,mode):
    record=repo/"docs/verification/IM-03/vmulti-harmonic-v1/horizontal-span-extension-v1"
    raw=(record/"d0-m16-n128.json").read_bytes()
    manifest=json.loads((record/"manifest.json").read_bytes())
    if manifest["artifacts"][str((record/"d0-m16-n128.json").relative_to(repo))]!=sha256(raw).hexdigest():
        raise ValueError("Wrong prior M16 load bytes")
    previous=json.loads(raw)
    if previous["case"]!=[0,16,128] or grid.BLOCK!=64 or grid.RULES!=((24,2),(48,4)):
        raise ValueError("Original M16 setup changed")
    ref,frozen=grid.load_inputs(repo)
    reduced=horizontal_wake.reduce_wake(ref)
    ticks={24:0.,48:0.}
    counts={24:0,48:0}
    capture={}
    started=monotonic()

    def tracked(*args):
        order=args[-1]
        t=monotonic()
        value=reduced(*args)
        ticks[order]+=monotonic()-t
        counts[order]+=1
        blocks=sum(counts.values())
        if blocks%16==0:
            print(f"M16 frozen assembly rule-batches {blocks}/128",file=sys.stderr,flush=True)
        if mode=="probe" and blocks==2:
            raise EndOfProbe
        return value

    ref.additive_wake=tracked
    original=grid.assemble
    def capture_assembly(*args):
        matrices=original(*args)
        if len(matrices)!=2 or any(v.shape!=(4096,4096) for v in matrices):
            raise ValueError("M16 missing original full matrix")
        capture["fine"]=matrices[1]
        capture["assembly_seconds"]=monotonic()-started
        return matrices
    grid.assemble=capture_assembly

    try:
        report=grid.solve_grid(ref,frozen,0,16,128)
    except EndOfProbe:
        return dict(mode="probe",rule_batches=counts,projection_and_two_rules_seconds=monotonic()-started,
                    moving_seconds=ticks,worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    if mode!="full" or counts!={24:64,48:64}:
        raise ValueError("Not all original quadrature batches completed")
    now=monotonic()
    new=np.asarray(report["loads"],dtype=np.float64)
    old=np.asarray(previous["loads"],dtype=np.float64)
    if not np.array_equal(new.view(np.uint64),old.view(np.uint64)):
        raise ValueError("Frozen M16 load bits differ from the reproduced load")
    for key in ("reference_sha256","frozen_observations_sha256","case","motions","wake_length_m",
                "flows_mps","omega_rad_s","moment_origin_m","age_base_panels"):
        if report[key]!=previous[key]:
            raise ValueError(f"Frozen M16 context changed at {key}")
    if report["checks"]!=previous["checks"]:
        raise ValueError("Frozen four-RHS residual or cross-rule check changed")
    out.mkdir(exist_ok=True)
    archive=out/"gauss-48.npy"
    if archive.exists():
        raise FileExistsError(archive)
    pending=out/"gauss-48.pending.npy"
    with pending.open("xb") as file:
        np.save(file,capture["fine"],allow_pickle=False)
    with pending.open("rb") as file:
        sum48=file_digest(file,"sha256").hexdigest()
    pending.rename(archive)
    return dict(mode="full",rows=4096,load_complex_count=16,
                all_archived_load_bits_equal=True,frozen_rhs_and_rule_checks_equal=True,
                old_report_sha256=sha256(raw).hexdigest(),matrix_sha256=sum48,matrix_bytes=archive.stat().st_size,
                rule_batches=counts,moving_seconds=ticks,assembly_seconds=capture["assembly_seconds"],
                both_original_solves_seconds=now-started-capture["assembly_seconds"],
                total_seconds=monotonic()-started,
                worker_peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("mode",choices=["probe","full"])
    a=p.parse_args()
    print(json.dumps(main(a.repo,a.out,a.mode),indent=2))
