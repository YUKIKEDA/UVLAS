"""Propagate the independently audited whole-matrix perturbation to the known observable."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import arb, ctx

ctx.prec=96
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
Q48_SHA="5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be"
LOAD_SHA="8026aa60fac00a1075a2095956d063e35fa81224dc5dba20c535afbfe78e464b"


def read(path):
    return json.loads(path.read_bytes())


def main(repo,independent):
    evidence=repo/BASE
    full=read(evidence/"stored-inverse-defect-v1/full.json")
    inverse_options=read(evidence/"stored-inverse-defect-v1/operator-budget.json")
    direct=read(independent)
    if full["matrix_sha256"]!=Q48_SHA or direct["checked_rows"]!=8192 or direct["checked_release_coefficients"]!=2097152:
        raise ValueError("Expected the complete same-matrix, same-observable proof")
    raw=(evidence/"observable-dual-phase-pilot-v1/m32.json").read_bytes()
    finite=full["whole_original_observable"]
    if sha256(raw).hexdigest()!=finite["original_reused_residual_sha256"]:
        raise ValueError("Different frozen primal/dual residual")
    stored=(evidence/"horizontal-joint-extension-v1/d0-m32-n128.json").read_bytes()
    if sha256(stored).hexdigest()!=LOAD_SHA:
        raise ValueError("Different frozen load observation")
    residual=json.loads(raw)
    my=json.loads(stored)["loads"][1][1][1]
    norm=(arb(my[0])**2+arb(my[1])**2).sqrt().lower()
    k=arb(full["exact_original_Q48_inverse_norm_inf_upper"]).upper()
    scale_x=arb(inverse_options["represented_gamma_inf_upper"]).upper()
    scale_z=arb(inverse_options["dual_candidate_l1_upper"]).upper()
    e=arb(direct["largest_combined_row"][1]).upper()
    ke=(k*e).upper()
    if not ke<1:
        raise ValueError("Continuous-side inverse test failed")
    gain=(k/(1-ke)).upper()
    get=lambda field:arb(residual[field]).upper()
    residual_x=(get("residual_norminf")+e*scale_x).upper()
    residual_z=(get("dual_defect_norm1")+e*scale_z).upper()
    known=(get("nominal_load_gap")+get("dual_residual_action")).upper()
    load=(known+e*scale_x*scale_z+gain*residual_x*residual_z).upper()
    phase=(load/norm).asin()*180/arb.pi()
    if not phase.upper()<=arb("0.036008"):
        raise ValueError("Target matrix age share of the phase budget not satisfied")
    print(json.dumps(dict(
        scope="Horizontal M32/N128, closed ideal wake of length 128 m, tail My "
              "under main-wing pitch, with the same reconstructed rhs/load map.",
        full_operator_row_l1_upper=str(e),continuous_inverse_norm_upper=str(gain),
        load_circle_upper_Nm=str(load),relative_load_amplitude_upper_percent=str((100*load/norm).upper()),
        phase_upper_deg=str(phase.upper()),adopted_phase_share_deg="0.036008"),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("independent",type=Path)
    args=p.parse_args()
    main(args.repo,args.independent)
