"""Independent M64 row, inverse, and phase reconciliation."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

import certify_phase as phase
from m64_conditions import exact_fraction
from inverse_probe import M64_SHA

ctx.prec=96
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
N=128
SIZE=16384
TARGET=arb("1e-6")


def read(path):
    return json.loads(path.read_bytes())


def mirror(i):
    return i//N*N+N-1-i%N


def reconcile_operator(directory):
    raw=(directory/"numeric.json").read_bytes()
    summary=read(directory/"summary.json")
    ticket=read(directory/"ticket.json")
    if ticket["archive_sha256"]!=M64_SHA:
        raise ValueError("M64 operator evidence refers to a different archive")
    expected=[i for i in range(SIZE) if i%N<N//2]
    if ticket["mode"]!="full" or ticket["representative_rows"]!=expected:
        raise ValueError("Unverified complete M64 operator")
    if sha256(raw).hexdigest()!=summary["sha256"]:
        raise ValueError("Changed M64 full operator evidence")
    operator=json.loads(raw)
    remaining=set(range(SIZE))
    count_static=0
    count_dynamic=0
    total=arb(0)
    row_owner=None
    for pair,wake in zip(operator["static"],operator["dynamic"],strict=True):
        if not len(pair)==2 or wake["row"]%N>=N//2:
            raise ValueError("Wrong representative row")
        if wake["mirror"]!=mirror(wake["row"]):
            raise ValueError("Wrong M64 mirrored row")
        if wake["near_individual_columns"]+wake["near_box_columns"]!=256:
            raise ValueError("Incomplete M64 release count")
        if len(wake["dynamic_plus_addition_l1_upper"])!=2:
            raise ValueError("Incomplete dynamic plus addition term")
        for side,owner in enumerate((wake["row"],wake["mirror"])):
            if owner not in remaining or pair[side][0]!=owner:
                raise ValueError("Lost one-to-one static and dynamic owner")
            remaining.remove(owner)
            if len(pair[side])!=6:
                raise ValueError("Missing a static component")
            static=arb(pair[side][1])
            dynamic=arb(wake["dynamic_plus_addition_l1_upper"][side]).upper()
            if not static>=0 or not dynamic>=arb(wake["total_analytic_l1_upper"]).lower():
                raise ValueError("Error component was omitted")
            row=(static+dynamic).upper()
            if row>total:
                total,row_owner=row,owner
            count_static+=SIZE
            count_dynamic+=256
    if remaining or row_owner is None or not total<TARGET:
        raise ValueError("Unverified complete M64 operator")
    if (count_static!=summary["exact_static_coefficients"] or count_dynamic!=summary["dynamic_coefficients"]
            or row_owner!=summary["combined_max"][0]
            or not total.overlaps(arb(summary["combined_max"][1]))):
        raise ValueError("Independent M64 aggregate differs")
    return dict(max_operator_delta=str(total),controlling_row=row_owner,
                exact_static_count=count_static,continuum_wake_columns=count_dynamic,
                operator_evidence_sha256=summary["sha256"])


def inverse_summary(even,odd):
    certified=[]
    for artifact,sign in ((even,1),(odd,-1)):
        if artifact["n"]!=8192 or artifact["sign"]!=sign or artifact["source_sha256"]!=M64_SHA:
            raise ValueError("Wrong M64 inverse subspace")
        if artifact["inner_block"]!=4096 or not artifact["capped_integer_sum"]<2**53:
            raise ValueError("Unproved split integer magnitude")
        eta=arb(artifact["eta_upper"]).upper()
        inv_norm=arb(artifact["ordinary_inverse_quantized_norm_upper"]).upper()
        if not eta<1:
            raise ValueError("Incomplete Neumann proof for parity block")
        recomputed=(inv_norm/(1-eta)).upper()
        reported=arb(artifact["inverse_norm_upper"]).upper()
        if not abs(recomputed-reported).upper()<arb("1e-23")*recomputed:
            raise ValueError("Reported Neumann bound is inconsistent")
        certified.append(max(recomputed,reported))
    parity=sum(certified).upper()
    skew=arb(even["archive_mirror_defect_upper"]).upper()
    if not parity*skew<1:
        raise ValueError("M64 non-even archive needs a valid skew correction")
    result=(parity/(1-parity*skew)).upper()
    if not result<100:
        raise ValueError("M64 full inverse exceeds diagnostic target")
    return result


def fold(repo,delta,k):
    b=repo/BASE
    rhs=phase.inputs(phase.geometry(64,128)[-1])
    bmax=max(abs(rhs[i,1]).upper() for i in range(rhs.nrows()))
    saved=read(b/"observable-dual-phase-pilot-v1/m64.json")
    qload=(b/"horizontal-m64-chord-extension-v1/d0-m64-n128.json").read_bytes()
    if sha256(qload).hexdigest()!=saved["archive_load_sha256"]:
        raise ValueError("M64 observable SHA changed")
    value=json.loads(qload)["loads"][1][1][1]
    norm=(arb(value[0])**2+arb(value[1])**2).sqrt().lower()
    res=lambda field:arb(saved[field]).upper()
    r=res("residual_norminf")
    d=res("dual_defect_norm1")
    z=res("dual_norm1")
    x=(k*(bmax+r)).upper()
    if not k*delta<1:
        raise ValueError("No continuous inverse at given operator width")
    k_continuous=(k/(1-k*delta)).upper()
    total=(res("nominal_load_gap")+res("dual_residual_action")+delta*z*x+
           k_continuous*(r+delta*x)*(d+delta*z)).upper()
    phase_bound=((total/norm).asin()*180/phase.PI).upper()
    if not phase_bound<=arb("0.036008"):
        raise ValueError("M64 local phase budget exceeded")
    return dict(m64_rhs_bound=str(bmax),m64_gamma_conditional_upper=str(x),
                m64_continuous_inverse_upper=str(k_continuous),m64_load_circle_upper=str(total),
                m64_relative_amplitude_percent_upper=str((100*total/norm).upper()),
                m64_phase_width_upper_deg=str(phase_bound))


def observation(repo,m64_phase):
    base=repo/BASE
    observed=read(base/"horizontal-m64-chord-extension-v1/chord.json")
    values=next(q for q in observed["observations"] if (q["wing"],q["quantity"],q["drive"])==
                ("tail","My","main-pitch"))["exact_phase_intervals_deg"]
    d0=exact_fraction(values["previous"][1]).upper()
    d1=exact_fraction(values["next"][0]).lower()
    m32=arb(read(base/"dynamic-all-mirror-continuous-v1/observable.json")["phase_upper_deg"]).upper()
    m16=arb("0.036008")
    older=(d0+m16+m32).upper()
    newer=(d1-m32-m64_phase).lower()
    threshold=(arb("0.6")*older/(arb("0.6")+older)).upper()
    if not newer>threshold:
        raise ValueError("Conditional observation separation is inconclusive")
    return dict(older_increment_upper=str(older),newer_increment_lower=str(newer),
                threshold_upper=str(threshold),conditional_margin_lower=str((newer-threshold).lower()),
                m16_scope="Retains 0.036008 deg as a condition until independently certified.")


def main(args):
    op=reconcile_operator(args.operator)
    k=inverse_summary(read(args.inverse/"even.json"),read(args.inverse/"odd.json"))
    delta=arb(op["max_operator_delta"]).upper()
    proof=fold(args.repo,delta,k)
    ob=observation(args.repo,arb(proof["m64_phase_width_upper_deg"]).upper())
    print(json.dumps(dict(scope="Horizontal M64/N128, ideal closed wake 128 m; tail My due to main pitch.",
                          operator=op,archived_inverse_norm_upper=str(k),
                          phase=proof,conditional_observation=ob),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("operator",type=Path)
    p.add_argument("inverse",type=Path)
    main(p.parse_args())
