"""Certify the sixteen joint-grid kernel contrasts and report axial diagnostics."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import arb
import numpy as np

import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bound
import m64_split_inverse as inverse
import positive_observations as observe
import static_sweep

BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
FROZEN=Path("tests/aero/fixtures/vmulti-harmonic-ideal-v1.json")


def receipt(root,core,data,refs):
    destination=root/f"dual-{core}.json"
    path=root/core/"q-positive-48.npy"
    recorded=bound.read(root/core/"archive.json")
    angle,m,n=recorded["case"]
    if angle!=5 or recorded["core_m"]!={"ideal":0.,"positive":1e-5}[core]:
        raise ValueError("Observation archive owner differs")
    _,q,_,_,b,l,_,_,_,mirror=data
    rows=np.array([i for i in range(len(q)) if i%n<n//2])
    digest=recorded["raw_sha256"]
    actual=observe.raw(path,digest)
    if destination.exists():
        r=bound.read(destination)
        if r["archive_sha256"]!=digest or r["case"]!=[angle,m,n] or r["core_m"]!=recorded["core_m"]:
            raise ValueError("Reused dual is from another 3D case")
        return r
    now=monotonic()
    inverse.M64_SHA=digest
    even=inverse.certify(actual,rows,mirror[rows],1)
    odd=inverse.certify(actual,rows,mirror[rows],-1)
    norm=(bound.upper(even["inverse_norm_upper"])+bound.upper(odd["inverse_norm_upper"])).upper()
    bridge=bound.upper(even["archive_mirror_defect_upper"])
    if not norm*bridge<1:
        raise ValueError("Cannot bridge original 3D archive")
    upper=(norm/(1-norm*bridge)).upper()
    g,z,t=observe.candidates(actual,b,l)
    solved,_,_=observe.qualify(actual,b,l,g,z)
    if core=="ideal" and refs:
        for value,raw in zip(solved["observables"],np.array(refs).reshape((4,4,2)).reshape((16,2)),strict=True):
            correct=bound.complex_ball(value["corrected_frozen"])
            if not (abs(correct-observe.ez(complex(*raw))).upper()/abs(correct).lower())<arb("1e-10"):
                raise ValueError("Small grid differs from frozen 5-degree observations")
    report=dict(case=[angle,m,n],core_m=recorded["core_m"],archive_sha256=digest,
                inverse=dict(even=even,odd=odd,original_upper=str(upper)),
                solve=t,residuals=solved,elapsed_seconds=monotonic()-now)
    static_sweep.atomic_byte_output(destination,static_sweep.canonical(report))
    return report


def operator(root,label,dual):
    p=root/f"proof-{label}"
    data=bound.read(p/"summary.json")
    case=dual["case"]
    script=Path(__file__).with_name("certify_dihedral.py")
    if (not data["full"] or data["case"]!=case or data["core_m"]!=dual["core_m"]
            or data["source_sha256"]!=sha256(script.read_bytes()).hexdigest()
            or data["archive_sha256"]!=dual["archive_sha256"] or data["original_rows"]!=2*case[1]*case[2]):
        raise ValueError("Missing a full same-kernel, same-grid 3D certificate")
    exact=(p/"numeric.json").read_bytes()
    if sha256(exact).hexdigest()!=data["data_sha256"]:
        raise ValueError("3D original coefficient proof changed")
    angles,m,n=case
    size=2*m*n
    seen=set()
    worst=(arb(0),None)
    for row in json.loads(exact):
        i,j=row["row"],row["mirror"]
        if i%n>=n//2 or j!=i//n*n+n-1-i%n or i in seen or j in seen:
            raise ValueError("Bad proof owners for 3D original coefficient")
        if row["near_individual_columns"]+row["near_box_columns"]!=2*n:
            raise ValueError("Unproved 3D release coefficient")
        seen.update((i,j))
        for member,s,d in zip((i,j),row["static"],row["dynamic_plus_addition_l1_upper"],strict=True):
            if not arb(d).upper()>=arb(row["total_analytic_l1_upper"]).lower():
                raise ValueError("Archived dynamic residual omits continuum")
            worst=max(worst,((bound.upper(s)+bound.upper(d)).upper(),member))
    if (seen!=set(range(size)) or data["static_coefficients"]!=size**2
            or data["release_coefficients"]!=size*2*n or worst[1]!=data["worst_row"]
            or not worst[0].overlaps(arb(data["operator_delta_upper"]))):
        raise ValueError("Cannot reproduce 3D original-row bound")
    return worst[0]


def difference(new,r_new,old,r_old):
    hi=(abs(new-old).upper()+r_new+r_old).upper()
    denominator=(abs(old).lower()-r_old).lower()
    if not denominator>0 or not hi<denominator:
        raise ValueError("Unresolved 3D observation scale")
    sine=(hi/denominator).upper()
    return dict(absolute_upper=str(hi),amplitude_relative_percent_upper=str((100*sine).upper()),
                phase_deg_upper=str((sine.asin()*180/phase.PI).upper()))


def finite_delta(v,center):
    change=(abs(center)/abs(v)-1)*100
    phase_deg=(center/v).arg()*180/phase.PI
    return dict(signed_amplitude_percent=str(change),signed_phase_deg=str(phase_deg))


def main(repo,out,operation):
    archive=bound.read(out/"ideal"/"archive.json")
    angle,m,n=archive["case"]
    observe.M,observe.N,observe.SIZE=m,n,2*m*n
    data=geometry.geometry(repo,m,n)
    refs={tuple(row["case"]):row["loads"] for row in bound.read(repo/FROZEN)["records"]}
    dual={core:receipt(out,core,data,refs.get((angle,m,n))) for core in ("ideal","positive")}
    if operation=="arithmetic":
        return
    widths={k:operator(out,k,v) for k,v in dual.items()}
    given={k:bound.upper(v["inverse"]["original_upper"]) for k,v in dual.items()}
    results=[]
    for ideal,positive in zip(*(dual[k]["residuals"]["observables"] for k in ("ideal","positive")),strict=True):
        if any(ideal[k]!=positive[k] for k in ("wing_quantity","drive")):
            raise ValueError("Different 3D observation row or drive")
        i,e0=bound.observation(ideal,given["ideal"],widths["ideal"])
        p,ee=bound.observation(positive,given["positive"],widths["positive"])
        results.append(dict(wing_quantity=ideal["wing_quantity"],drive=ideal["drive"],
                            ideal_center=str(i),
                            ideal_radius=str(e0),positive_center=str(p),positive_radius=str(ee),
                            contrast=difference(p,ee,i,e0)))
    report=dict(case=[angle,m,n],operator_delta_upper={k:str(v) for k,v in widths.items()},
                inverse_upper={k:str(v) for k,v in given.items()},observations=results)
    if (m,n)==(16,64):
        old=[refs[(angle,8,32)],
             *(bound.read(repo/BASE/"dihedral-axis-extension-v1"/f"d5-m{a}-n{b}.json")["loads"]
               for a,b in ((16,32),(8,64)))]
        for flat,row,rec in zip(zip(*(np.array(v).reshape((16,2)) for v in old),strict=True),
                                results,dual["ideal"]["residuals"]["observables"],strict=True):
            baseline,chord,span=(observe.ez(complex(*z)) for z in flat)
            new=bound.complex_ball(rec["corrected_frozen"])
            # These are finite stored-center differences, with no claim of
            # independent uncertainty for the three earlier grids.
            row["spatial_stored_diagnostics"]={
                "m16n32_to_m16n64":finite_delta(chord,new),
                "m8n64_to_m16n64":finite_delta(span,new),
                "m8n32_to_m16n64":finite_delta(baseline,new),
                "mixed_over_joint_percent":str(100*abs(new-chord-span+baseline)/abs(new))}
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("operation",choices=("arithmetic","combine"))
    a=p.parse_args()
    main(a.repo,a.out,a.operation)
