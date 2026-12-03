"""Independently reconcile M16 full evidence and all three chord phases."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

import certify_phase as phase
from m64_conditions import exact_fraction

ctx.prec=96
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
N=128
M=16
SIZE=4096
LIMIT=arb("0.036008")


def read(p):
    return json.loads(p.read_bytes())


def mirror(i):
    return i//N*N+N-1-i%N


def operator(path,sha):
    ticket=read(path/"ticket.json")
    summary=read(path/"summary.json")
    if (ticket["mode"]!="full" or ticket["archive_sha256"]!=sha
            or ticket["rows"]!=[i for i in range(SIZE) if i%N<N//2]):
        raise ValueError("M16 full operator proof is incomplete or from another matrix")
    raw=(path/"numeric.json").read_bytes()
    if sha256(raw).hexdigest()!=summary["numeric_sha256"]:
        raise ValueError("M16 operator data changed")
    values=json.loads(raw)
    required=set(range(SIZE))
    total=arb(0)
    maximum=None
    for static,wake in zip(values["static"],values["dynamic"],strict=True):
        if wake["mirror"]!=mirror(wake["row"]):
            raise ValueError("Wrong M16 mirrored owner")
        if wake["near_individual_columns"]+wake["near_box_columns"]!=256:
            raise ValueError("Missing M16 release-column proof")
        if len(wake["dynamic_plus_addition_l1_upper"])!=2:
            raise ValueError("Lost an M16 dynamic-and-addition allowance")
        for side,ident in enumerate((wake["row"],wake["mirror"])):
            if ident not in required or static[side][0]!=ident or len(static[side])!=6:
                raise ValueError("M16 original row ownership changed")
            required.remove(ident)
            s=arb(static[side][1])
            w=arb(wake["dynamic_plus_addition_l1_upper"][side]).upper()
            if not s>=0 or not w>=arb(wake["total_analytic_l1_upper"]).lower():
                raise ValueError("An M16 error component was omitted")
            augmented=(s+w).upper()
            if augmented>total:
                total,maximum=augmented,ident
    if (required or maximum is None or summary["exact_static"]!=SIZE**2
            or summary["dynamic_coefficients"]!=SIZE*256
            or summary["combined_max"][0]!=maximum
            or not total.overlaps(arb(summary["combined_max"][1]))):
        raise ValueError("M16 operator coverage or maximum differs")
    return total,maximum


def inverse(directory,sha):
    norms=[]
    skew=None
    for sign,name in ((1,"even"),(-1,"odd")):
        r=read(directory/f"inverse-{name}.json")
        if (r["sign"]!=sign or r["n"]!=SIZE//2 or r["source_sha256"]!=sha
                or r["inner_block"]!=4096 or not r["capped_integer_sum"]<2**53):
            raise ValueError("M16 parity inverse block inputs changed")
        defect=arb(r["eta_upper"]).upper()
        if not defect<1:
            raise ValueError("M16 inverse defect did not pass")
        norm=(arb(r["ordinary_inverse_quantized_norm_upper"]).upper()/(1-defect)).upper()
        stored=arb(r["inverse_norm_upper"]).upper()
        if not (abs(norm-stored)<arb("1e-23")*norm):
            raise ValueError("M16 parity inverse recomputation differs")
        norms.append(max(norm,stored))
        if sign==1:
            skew=arb(r["archive_mirror_defect_upper"]).upper()
    symmetric=sum(norms).upper()
    if not symmetric*skew<1:
        raise ValueError("M16 archived asymmetry correction failed")
    return (symmetric/(1-symmetric*skew)).upper()


def phase_proof(repo,root,k,error,sha):
    previous_path=repo/BASE/"horizontal-span-extension-v1/d0-m16-n128.json"
    prior=previous_path.read_bytes()
    residual=read(root/"residual.json")
    if ((residual["original_rows"],residual["even_candidate_rows"])!=(SIZE,SIZE//2)
            or residual["archive_load_sha256"]!=sha256(prior).hexdigest()
            or residual["archive_matrix_sha256"]!=sha):
        raise ValueError("M16 residual source does not match archived observable")
    load=json.loads(prior)["loads"][1][1][1]
    mag=(arb(load[0])**2+arb(load[1])**2).sqrt().lower()
    rhs=phase.inputs(phase.geometry(M,N)[-1])
    b=max(abs(rhs[i,1]).upper() for i in range(rhs.nrows()))
    val=lambda name:arb(residual[name]).upper()
    r,d,z=val("residual_norminf"),val("dual_defect_norm1"),val("dual_norm1")
    x=(k*(b+r)).upper()
    if not k*error<1:
        raise ValueError("M16 continuous operator inverse test failed")
    continuation=(k/(1-k*error)).upper()
    rad=(val("nominal_load_gap")+val("dual_residual_action")+error*x*z+
         continuation*(r+error*x)*(d+error*z)).upper()
    e=(rad/mag).asin()*180/phase.PI
    if not e.upper()<LIMIT:
        raise ValueError("M16 age-phase budget exceeded")
    return dict(rhs_inf_upper=str(b),gamma_inf_upper=str(x),continuation_inverse_upper=str(continuation),
                load_circle_upper_Nm=str(rad),phase_upper_deg=str(e.upper()),
                amplitude_relative_percent_upper=str((100*rad/mag).upper()))


def three_grid(repo,e16):
    k=repo/BASE
    data=read(k/"horizontal-m64-chord-extension-v1/chord.json")
    obs=next(v for v in data["observations"] if
             (v["wing"],v["quantity"],v["drive"])==("tail","My","main-pitch"))
    evidence=obs["exact_phase_intervals_deg"]
    previous=exact_fraction(evidence["previous"][1]).upper()
    recent=exact_fraction(evidence["next"][0]).lower()
    e32=arb(read(k/"dynamic-all-mirror-continuous-v1/observable.json")["phase_upper_deg"]).upper()
    e64=arb(read(k/"m64-all-row-continuous-v1/full-combined.json")["phase"]["m64_phase_width_upper_deg"]).upper()
    earlier=(previous+e16+e32).upper()
    next_increment=(recent-e32-e64).lower()
    threshold=(arb("0.6")*earlier/(arb("0.6")+earlier)).upper()
    if not next_increment>threshold:
        raise ValueError("Certified three-grid phase increments do not separate")
    return dict(observable="tail My, main-pitch",old_increment_upper_deg=str(earlier),
                new_increment_lower_deg=str(next_increment),threshold_upper_deg=str(threshold),
                signed_separation_lower_deg=str((next_increment-threshold).lower()),
                scope="Rules out the specified uniform geometric-tail sufficient condition only.")


def main(args):
    captured=read(args.out/"capture-full.json")
    if not captured["all_archived_load_bits_equal"] or not captured["frozen_rhs_and_rule_checks_equal"]:
        raise ValueError("Frozen M16 entry condition missing")
    digest=captured["matrix_sha256"]
    delta,row=operator(args.out/"operator-all",digest)
    k=inverse(args.out,digest)
    phase=phase_proof(args.repo,args.out,k,delta,digest)
    separation=three_grid(args.repo,arb(phase["phase_upper_deg"]).upper())
    print(json.dumps(dict(raw_matrix_sha256=digest,whole_delta_l1_upper=str(delta),
                          controlling_original_row=row,stored_inverse_inf_upper=str(k),
                          phase=phase,three_grid=separation),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("out",type=Path)
    main(p.parse_args())
