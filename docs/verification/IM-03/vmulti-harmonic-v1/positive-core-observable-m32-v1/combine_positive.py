"""Independent whole-matrix and observable perturbation accounting."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

from flint import acb,arb,ctx

ctx.prec=96
BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")
IDEAL_SHA="5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be"
SIZE=8192
PI=arb.pi()


def read(path):
    return json.loads(path.read_bytes())


def upper(s):
    return arb(s).upper()


def complex_ball(mapping):
    return acb(arb(mapping["real"]),arb(mapping["imag"]))


def verify_operator(location,sha):
    source=read(location/"ticket.json")
    stats=read(location/"summary.json")
    raw=(location/"numeric.json").read_bytes()
    proof_source=Path(__file__).with_name("positive_certify.py")
    if (not source["full"] or source["archive_sha256"]!=sha or source["core_m"]!="1e-5"
            or source["source_sha256"]!=sha256(proof_source.read_bytes()).hexdigest()):
        raise ValueError("No full positive operator evidence for this Q48")
    if stats["numeric_sha256"]!=sha256(raw).hexdigest():
        raise ValueError("Positive numerical evidence changed")
    matrix=json.loads(raw)
    expected=set(range(SIZE))
    maximum=arb(0)
    owner=None
    controls=columns=0
    for pair,part in zip(matrix["static"],matrix["dynamic"],strict=True):
        member=part["row"]
        reflection=member//128*128+127-member%128
        if member%128>=64 or part["mirror"]!=reflection:
            raise ValueError("Positive mirrored receiving row lost")
        if part["near_box_columns"]+part["near_individual_columns"]!=256:
            raise ValueError("Positive proof dropped a release column")
        if len(part["dynamic_plus_addition_l1_upper"])!=2:
            raise ValueError("Missing positive age contribution")
        controls+=len(part["continuous_controls"])
        for side,row in enumerate((member,reflection)):
            if row not in expected or pair[side][0]!=row or len(pair[side])!=6:
                raise ValueError("Different positive static owner")
            expected.remove(row)
            a=arb(pair[side][1])
            w=upper(part["dynamic_plus_addition_l1_upper"][side])
            if not w>=arb(part["total_analytic_l1_upper"]).lower() or not a>=0:
                raise ValueError("Omitted positive analytic remainder or static coefficient")
            complete=(a+w).upper()
            if complete>maximum:
                maximum,owner=complete,row
            columns+=256
    if (expected or owner is None or stats["original_rows"]!=SIZE or columns!=SIZE*256
            or columns!=stats["release_coefficients"] or stats["static_coefficients"]!=SIZE**2
            or stats["positive_direct_wake_controls"]!=controls
            or owner!=stats["maximum"][0] or not maximum.overlaps(arb(stats["maximum"][1]))):
        raise ValueError("Positive operator whole-row count or maximum differs")
    return maximum,owner,controls


def positive_inverse(root,sha):
    sides=[]
    skew=None
    for label,sign in (("even",1),("odd",-1)):
        r=read(root/f"inverse-{label}.json")
        if (r["n"]!=SIZE//2 or r["sign"]!=sign or r["source_sha256"]!=sha
                or r["capped_integer_sum"]>=2**53):
            raise ValueError("Wrong positive archived inverse scope")
        defect=upper(r["eta_upper"])
        if not defect<1:
            raise ValueError("Positive archived matrix inverse defect failed")
        norm=(upper(r["ordinary_inverse_quantized_norm_upper"])/(1-defect)).upper()
        stated=upper(r["inverse_norm_upper"])
        if not abs(norm-stated).upper()<arb("1e-23")*norm:
            raise ValueError("Positive parity inverse check differs")
        sides.append(max(norm,stated))
        if sign==1:
            skew=upper(r["archive_mirror_defect_upper"])
    whole=sum(sides).upper()
    if not whole*skew<1:
        raise ValueError("Positive archived mirror defect not contained")
    return (whole/(1-whole*skew)).upper()


def observation(r,k,delta):
    multiplier=(k*delta).upper()
    if not multiplier<1:
        raise ValueError("No certified continuum positive inverse")
    kc=(k/(1-multiplier)).upper()
    x=upper(r["gamma_inf"])
    z=upper(r["dual_l1"])
    p=(upper(r["primal_residual_inf"])+delta*x).upper()
    d=(upper(r["dual_residual_l1"])+delta*z).upper()
    radius=(delta*x*z+kc*p*d).upper()
    center=complex_ball(r["corrected_frozen"])
    if not abs(center).lower()>radius:
        raise ValueError("Unresolved near-zero observation")
    return center,radius


def main(repo,root):
    base=repo/BASE
    q=read(root/"full-assembly.json")
    measurements=read(root/"observations.json")
    sha=q["raw_sha256"]
    if measurements["positive_sha256"]!=sha or measurements["ideal_sha256"]!=IDEAL_SHA:
        raise ValueError("The two targets use different archived matrices")
    positive_delta,worst,controls=verify_operator(root/"operator-positive-full",sha)
    positive_gain=positive_inverse(root,sha)
    age_ideal=read(base/"dynamic-all-mirror-continuous-v1/observable.json")
    ideal_gain=read(base/"stored-inverse-defect-v1/full.json")
    if ideal_gain["matrix_sha256"]!=IDEAL_SHA:
        raise ValueError("The stored ideal-side inverse differs")
    delta0=upper(age_ideal["full_operator_row_l1_upper"])
    k0=upper(ideal_gain["exact_original_Q48_inverse_norm_inf_upper"])
    estimates=[]
    for pos,ideal in zip(measurements["positive"]["observables"],measurements["ideal"]["observables"],strict=True):
        key=(pos["wing_quantity"],pos["drive"])
        if key!=(ideal["wing_quantity"],ideal["drive"]):
            raise ValueError("Observation comparison changed side or excitation")
        cp,ep=observation(pos,positive_gain,positive_delta)
        cz,ez=observation(ideal,k0,delta0)
        gap=abs(cp-cz)
        amp_floor=(abs(cz).lower()-ez).lower()
        if not amp_floor>0:
            raise ValueError("Ideal amplitude floor unresolved")
        hi=(gap.upper()+ep+ez).upper()
        angle=((hi/amp_floor).asin()*180/PI).upper()
        if not angle.is_finite():
            raise ValueError("Core phase disk is not resolved")
        estimates.append(dict(wing_quantity=key[0],drive=key[1],
                              positive_age_radius=str(ep),ideal_age_radius=str(ez),
                              corrected_center_core_gap_upper=str(gap.upper()),
                              continuous_core_difference_upper_si=str(hi),
                              units="N·m" if key[0].endswith("My") else "N",
                              continuous_core_amp_relative_percent_upper=str((100*hi/amp_floor).upper()),
                              continuous_core_phase_deg_upper=str(angle)))
    if len(estimates)!=16:
        raise ValueError("Not all horizontal positive observations were enclosed")
    # Subtract each side's independently certified age and rounding width.
    # A single entry lower bound already exceeds the Neumann bridge using
    # the available ideal inverse bound and an unweighted norm.
    witness=(arb(measurements["core_finite_single_coefficient_lower"]).lower()-positive_delta-delta0).lower()
    if not k0*witness>1:
        raise ValueError("Expected ineffective uniform core-vs-ideal test")
    target=next(x for x in estimates if x["wing_quantity"]=="tail_My" and x["drive"]=="main-pitch")
    print(json.dumps(dict(positive_true_operator_delta=str(positive_delta),
                          positive_true_operator_worst_row=worst,positive_direct_controls=controls,
                          positive_Q48_inverse_upper=str(positive_gain),
                          global_norm_lower_witness=str(witness),
                          ideal_neumann_factor_lower_for_certified_upper_inverse=str((k0*witness).lower()),
                          target_tail_My_main_pitch=target,observations=estimates,
                          selected_core_forcing=measurements["target_cross_forcing"]),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    main(a.repo,a.root)
