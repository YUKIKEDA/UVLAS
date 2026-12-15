"""Carry the even certificate through the signed semi-infinite tail and phase gate."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
import json
import multiprocessing as mp
from pathlib import Path
from time import monotonic

from flint import acb,arb
import numpy as np

import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bound
import compare_axes as comparison
import even_solver as even
import high_endpoint as high
import positive_observations as observe
import static_sweep
import tail_dihedral as broad

BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
STATE=None


def full_operator(root,archive):
    proof=root/"proof-ideal"
    card=bound.read(proof/"summary.json")
    grid=archive["case"]
    _,m,n=grid
    size=2*m*n
    written=(proof/"numeric.json").read_bytes()
    if (not card["full"] or card["case"]!=grid or card["core_m"]!=0
            or card["archive_sha256"]!=archive["raw_sha256"] or card["original_rows"]!=size
            or card["static_coefficients"]!=size**2 or card["release_coefficients"]!=2*n*size
            or sha256(written).hexdigest()!=card["data_sha256"]):
        raise ValueError("Full original-row proof has a different 5-degree archive")
    old=arb(card["operator_delta_upper"])
    seen=set()
    worst=(arb(0),0)
    for row in json.loads(written):
        i,j=row["row"],row["mirror"]
        if (i%n>=n//2 or j!=i//n*n+n-1-i%n or i in seen or j in seen
                or row["near_box_columns"]+row["near_individual_columns"]!=2*n):
            raise ValueError("A whole-row or release column is missing")
        seen.update((i,j))
        for origin,s,d in zip((i,j),row["static"],row["dynamic_plus_addition_l1_upper"],strict=True):
            if not arb(d).upper()>=arb(row["total_analytic_l1_upper"]).lower():
                raise ValueError("Continuous quadrature remainder is missing")
            worst=max(worst,((bound.upper(s)+bound.upper(d)).upper(),origin))
    if seen!=set(range(size)) or not worst[0].overlaps(old) or worst[1]!=card["worst_row"]:
        raise ValueError("Whole-row upper bound did not reproduce")
    return worst[0],card["data_sha256"]


def identity(x,z):
    return sha256(x.astype("<c16",copy=False).tobytes()+z.astype("<c16",copy=False).tobytes()).hexdigest()


def retained_candidate(root,raw,left,right,b,l,archive):
    notice=root/"even-inverse.json"
    words=root/"even-state.npz"
    if notice.exists():
        r=bound.read(notice)
        if r["archive_sha256"]!=archive["raw_sha256"] or r["case"]!=archive["case"]:
            raise ValueError("Saved even solution is from another grid")
        with np.load(words,allow_pickle=False) as zipped:
            x,z=(zipped[k] for k in ("x","z"))
        if identity(x,z)!=r["primal_and_dual_sha256"]:
            raise ValueError("Saved folded primal or dual was changed")
        return bound.upper(r["archive_inverse_bound"]),bound.upper(r["fold_rounding_l1_upper"]),x,z,r
    k,fold,x,z,r=even.certify(even.EvenMatrix(raw,left,right,False),b,l)
    r.update(case=archive["case"],archive_sha256=archive["raw_sha256"])
    draft=words.with_suffix(".pending.npz")
    np.savez(draft,x=x,z=z)
    draft.replace(words)
    static_sweep.atomic_byte_output(notice,static_sweep.canonical(r))
    return bound.upper(r["archive_inverse_bound"]),bound.upper(r["fold_rounding_l1_upper"]),x,z,r


def tail_row(i):
    points,normals,edges,circulation=STATE
    q,n=points[i],normals[i]
    term=acb(0)
    unknown=arb(0)
    row=arb(0)
    remainder=arb(0)
    for (a,b,w),(g,abs_g) in zip(edges,circulation,strict=True):
        v=high.leading(q,n,a,b,high.LENGTH,arb(0))
        extra=high.analytic_remainder(q,a,b,high.LENGTH,w)
        term+=v*g
        unknown+=extra*abs_g
        row+=(abs(v)+extra).upper()
        remainder+=extra
    return i,observe.rz(term),str(unknown.upper()),str(row.upper()),str(remainder.upper())


def signed_tail(geometry_data,left,right,x,z,k,delta,r):
    global STATE
    _,points,normal,topo,*_=geometry_data
    size=len(points)
    map_position=np.empty(size,dtype=np.int64)
    map_position[left]=map_position[right]=np.arange(len(left))
    gamma=[observe.ez(v) for v in x]
    dual=[observe.ez(v) for v in z]
    g=[gamma[map_position[col]] for col,_,_ in topo.release]
    edges=[(a,b,broad.distance(a,b).upper()) for _,a,b in topo.release]
    STATE=points,normal,edges,[(v,abs(v).upper()) for v in g]
    start=monotonic()
    peak=0
    data=[]
    with ProcessPoolExecutor(max_workers=4,mp_context=mp.get_context("fork")) as p:
        for row,v in zip(left,p.map(tail_row,map(int,left),chunksize=16),strict=True):
            if row!=v[0]:
                raise ValueError("Signed tail omitted an original representative row")
            data.append(v)
            if len(data)%128==0:
                peak=max(peak,static_sweep.sample_process_rss())
                if peak>5*1024**2 or monotonic()-start>900:
                    raise ValueError("Signed folded tail exceeded its proof resources")
    terms=[bound.complex_ball(v[1]) for v in data]
    extra=[bound.upper(v[2]) for v in data]
    tails=[bound.upper(v[3]) for v in data]
    kf=(k/(1-k*delta)).upper()
    limit=max(tails)
    if not (k*delta<1 and kf*limit<1):
        raise ValueError("Continuous even inverse did not contract")
    ki=(kf/(1-kf*limit)).upper()
    w=[abs(v).upper() for v in dual]
    ep=(kf*(bound.upper(r["primal_residual_inf"])+delta*bound.upper(r["gamma_inf"]))).upper()
    ed=(kf*(bound.upper(r["dual_residual_l1"])+delta*bound.upper(r["dual_l1"]))).upper()
    stop=[(a+b*ep).upper() for a,b in zip(extra,tails,strict=True)]
    h=max((abs(v).upper()+a).upper() for v,a in zip(terms,stop,strict=True))
    multiplier=(sum(a*b for a,b in zip(w,tails,strict=True))+ed*limit).upper()
    corrected_tail=-sum(a*b for a,b in zip(dual,terms,strict=True))
    radius=(sum(a*b for a,b in zip(w,stop,strict=True))+ed*h+multiplier*ki*h).upper()
    c0,e0=bound.observation(r,k,delta)
    c=c0+corrected_tail
    e=(e0+radius).upper()
    return dict(wing_quantity=r["wing_quantity"],drive=r["drive"],center=observe.rz(c),radius=str(e),
                finite_center=observe.rz(c0),finite_radius=str(e0),tail_center=observe.rz(corrected_tail),
                tail_radius=str(radius),original_archived_rows=size,representative_rows=len(left),
                signed_release_coefficient_count=len(left)*len(edges),finite_continuous_even_inverse_upper=str(kf),
                infinite_even_inverse_upper=str(ki),tail_remainder_row_l1_upper=str(max(bound.upper(v[4]) for v in data)),
                signed_tail_elapsed_seconds=monotonic()-start,signed_tail_aggregate_rss_kib=peak)


def main(repo,root):
    even.proof.binary64_environment()
    archive=bound.read(root/"ideal/archive.json")
    f=root/"ideal/q-half-48.npy"
    if (archive["case"]!=[5,64,128] or archive["core_m"]!=0 or archive["rows"]!=16384
            or archive["stored_rows"]!=8192 or archive["physical_columns"]!=16384
            or geometry.digest(f)!=archive["raw_sha256"]):
        raise ValueError("Folded archive represents a different original action")
    left,right=even.ids(64,128)
    raw=np.load(f,allow_pickle=False,mmap_mode="r")
    if raw.shape!=(8192,16384) or raw.dtype!=np.complex128:
        raise ValueError("Incomplete folded input")
    data=geometry.geometry(repo,64,128)
    b,l,*_=even.finite_shape(data,left,right)
    original_delta,digest=full_operator(root,archive)
    k,fold,x,z,r=retained_candidate(root,raw,left,right,b,l,archive)
    del raw
    delta=(original_delta+fold).upper()
    observation=signed_tail(data,left,right,x,z,k,delta,r["record"])
    y=repo/BASE/"dihedral-infinite-mixed-v1"
    probe=next(q for q in bound.read(y/"high-m32n128.json")["observations"]
               if q["wing_quantity"]=="tail_My" and q["drive"]=="main-pitch")
    measured,distance,_=comparison.increment(probe,observation)
    gate=next(q for q in bound.read(y/"result.json")["observations"]
              if q["wing_quantity"]=="tail_My" and q["drive"]=="main-pitch")
    threshold=max(arb(gate["next_increment_max_optimistic_deg"]["upper"]).upper(),
                  arb("0.347682351").upper())
    strict=(distance.lower()-threshold).lower()
    previous_upper=arb(gate["latest_n128_chord_phase_deg"]["upper"]).upper()
    q_floor=(distance.lower()/previous_upper).lower()
    q_ceiling=arb(gate["finer_grid_q_ceiling_using_entire_phase_budget"]["upper"]).upper()
    record=r["record"]
    primal=(bound.upper(record["primal_residual_inf"])+delta*bound.upper(record["gamma_inf"])).upper()
    dual=(bound.upper(record["dual_residual_l1"])+delta*bound.upper(record["dual_l1"])).upper()
    result=dict(case=archive["case"],archive_sha256=archive["raw_sha256"],whole_original_proof_sha256=digest,
                original_action_delta_upper=str(original_delta),even_action_delta_upper=str(delta),
                original_finite_primal_residual_inf_upper=str(primal),
                original_finite_dual_residual_l1_upper=str(dual),
                even_inverse_upper=str(k),observation=observation,comparison_to_m32=measured,
                optimistic_next_phase_threshold_upper_deg=str(threshold),
                lower_distance_above_gate_deg=str(strict),
                observed_single_rate_lower=str(q_floor),permissible_single_rate_upper=str(q_ceiling),
                uncorrelated_rate_intervals_disjoint=q_floor>q_ceiling,
                one_geometric_rate_for_m32_refuted=strict>0)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    main(a.repo,a.root)
