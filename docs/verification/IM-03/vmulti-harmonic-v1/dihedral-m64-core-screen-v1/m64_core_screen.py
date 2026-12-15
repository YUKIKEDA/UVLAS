"""Small same-grid core probe, reusing the ideal half archive and primal/dual."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

from flint import acb,arb
import numpy as np

import adaptive_dynamic as age
import assemble_positive as assembly
import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bound
import dihedral_small as three
import dihedral_wake
import dual_phase
import half_archive
import positive_observations as observe
import static_sweep
import verified_inverse_bound as floats

M,N=64,128
SIZE=2*M*N
EPS=arb("1e-5")


def paired_coefficient(q,normal,closed,segments,row,col):
    receive=q[row]
    axis=normal[row]
    a0=arb(0)
    stat=acb(0)
    for a,b in phase.edges(closed[col]):
        stat+=three.projection(receive,axis,a,b,EPS)-three.projection(receive,axis,a,b,a0)
    dyn=acb(0)
    if col in segments:
        a,b=segments[col]
        end_a,end_b=phase.shift_x(a,phase.LENGTH),phase.shift_x(b,phase.LENGTH)
        def change(p,r,analytic=False):
            return (three.projection(receive,axis,p,r,EPS,analytic)-
                    three.projection(receive,axis,p,r,a0,analytic))
        terminal=change(end_b,end_a)
        def integrand(t,analytic):
            x,y=phase.shift_x(a,phase.U*t),phase.shift_x(b,phase.U*t)
            total=sum(change(p,r,analytic) for p,r in ((x,y),(y,end_b),(end_a,x)))
            return -phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*t).exp()*(total+terminal)
        dyn=acb.integral(integrand,0,phase.TERMINAL,abs_tol=arb("1e-19"),rel_tol=arb("1e-19"),
                        eval_limit=80_000,depth_limit=45)
    if not (stat+dyn).is_finite():
        raise ValueError("Unresolved direct same-grid core coefficient")
    return stat,dyn


def row_ceiling(data):
    result={}
    for r in data:
        for row,s,d in zip((r["row"],r["mirror"]),r["static"],
                           r["dynamic_plus_addition_l1_upper"],strict=True):
            result[row]=(arb(s).upper()+arb(d).upper()).upper()
    return result


class CompactRows:
    def __init__(self,ids,values,mirror):
        self.owner=dict(zip(ids,values,strict=True))
        self.mirror=mirror

    def __getitem__(self,ids):
        return np.stack([self.owner[int(i)] if int(i) in self.owner else
                         self.owner[int(self.mirror[i])][self.mirror] for i in ids])


def max_delta_bound(a,b):
    d=a-b
    return floats.positive_row_upper(floats.abs1_upper(np.nextafter(np.abs(d.real),np.inf),
                                                        np.nextafter(np.abs(d.imag),np.inf)))


def direct_controls(ref,wings,points,normals,panels,ages,te,rows,sample):
    checks=[]
    for order,sub in ((24,2),(48,4)):
        knots=ref.subdivide(ages,sub)
        q=points[rows]
        n=normals[rows]
        direct=ref.additive_wake(q,n,wings,float(EPS.mid()),knots,order)
        paired=dihedral_wake.reduced_wake(ref)(q,n,wings,float(EPS.mid()),knots,order)
        mutant=dihedral_wake.reduced_wake(ref,reverse_terminal=True)(
            q,n,wings,float(EPS.mid()),knots,order)
        whole=ref.ring_projection(q,n,panels,float(EPS.mid())).astype(np.complex128)
        whole[:,te]+=direct
        scale=np.linalg.norm(whole,axis=1)
        actual=float(np.max(np.linalg.norm(direct-paired,axis=1)/scale))
        stored=float(np.max(np.linalg.norm(whole-sample,axis=1)/scale))
        wrong=float(np.min(np.linalg.norm(mutant-direct,axis=1)/scale))
        if not (actual<1e-9 and stored<1e-9 and wrong>1e-10):
            raise ValueError("Positive-core direct original row or closure sign failed")
        checks.append(dict(order=order,direct_closed_relative=actual,
                           reconstructed_archived_relative=stored,terminal_sign_gap_lower=wrong))
    return checks


def main(repo,root):
    start=monotonic()
    floats.binary64_environment()
    archive=bound.read(root/"ideal/archive.json")
    inverse=bound.read(root/"even-inverse.json")
    observed=bound.read(root/"result.json")
    evidence=bound.read(root/"proof-ideal/summary.json")
    source=(root/"proof-ideal/numeric.json").read_bytes()
    if (archive["case"]!=[5,M,N] or archive["core_m"]!=0 or inverse["archive_sha256"]!=archive["raw_sha256"]
            or observed["archive_sha256"]!=archive["raw_sha256"] or evidence["archive_sha256"]!=archive["raw_sha256"]
            or evidence["data_sha256"]!=sha256(source).hexdigest() or not evidence["full"]):
        raise ValueError("Ideal archive, even inverse and physical row proof differ")
    matrix_name=root/"ideal/q-half-48.npy"
    if geometry.digest(matrix_name)!=archive["raw_sha256"]:
        raise ValueError("Ideal reference matrix changed")
    half=np.load(matrix_name,mmap_mode="r",allow_pickle=False)
    ideal=half_archive.MirrorRows(half,M,N)
    with np.load(root/"even-state.npz",allow_pickle=False) as data:
        x,z=data["x"],data["z"]
    if sha256(x.astype("<c16",copy=False).tobytes()+z.astype("<c16",copy=False).tobytes()).hexdigest()!=inverse[
            "primal_and_dual_sha256"]:
        raise ValueError("Ideal primal and dual provenance changed")
    ref,q,normal,topo,b,_,q64,n64,panels,mirrors=geometry.geometry(repo,M,N)
    if (ref.CORE_RADIUS!=float(EPS.mid()) or ref.LENGTH!=128 or ref.TERMINAL!=6.4
            or ref.FLOW.tolist()!=[20,0,0] or not phase.LENGTH==128 or not phase.U==20):
        raise ValueError("The selected core or retention case is not the same physical fixture")
    left=np.array([i for i in range(SIZE) if i%N<N//2])
    right=mirrors[left]
    full=np.empty(SIZE,dtype=np.complex128)
    full[left]=full[right]=x
    # The case extremes cover both owners, both closed-ring regions and
    # both independent selection rules for the existing solution.
    reps=sorted({0,63,8064,8127,8192,8255,16256,16319,
                 int(left[np.argmax(np.abs(x))]),int(left[np.argmax(np.abs(z))])})
    rows=np.r_[reps,mirrors[reps]]
    assembly.M,assembly.N,assembly.SIZE,assembly.CORE=M,N,SIZE,float(EPS.mid())
    assembly.prepare(repo,5)
    tref,wings,tq,tn,_,faces,ages,te=assembly.STATE
    pos,_t,_rss=assembly.form(np.array(reps))
    positive=CompactRows(reps,pos,mirrors)
    check=direct_controls(tref,wings,tq,tn,faces,ages,te,rows,positive[rows])
    _,fixtures,_,_=phase.geometry(M,N)
    closed=[tuple(three.shifted(v,i<M*N) for v in face) for i,face in enumerate(fixtures)]
    geometry.NORMALS={id(p):n for p,n in zip(q,normal,strict=True)}
    geometry.CORE=EPS
    age.TARGET=arb("3e-8")
    age.math_box_bound=geometry.box_bound
    age.individual_bound=geometry.individual
    age.enclose_finite=geometry.finite
    age.spans_for=geometry.spans
    phase.age_coefficient=geometry.reference
    geometry.STATE=M,N,q,normal,topo,q64,n64,panels,mirrors,ref,positive,closed
    plus=row_ceiling(geometry.worker(reps))
    old=row_ceiling([r for r in json.loads(source) if r["row"] in reps])
    if set(plus)!=set(rows) or set(old)!=set(rows):
        raise ValueError("A sampled representative or reflected row was not enclosed")
    delta=bound.upper(observed["even_action_delta_upper"])
    k=bound.upper(inverse["archive_inverse_bound"])
    if not k*delta<1:
        raise ValueError("Original ideal even inverse is unresolved")
    k0=(k/(1-k*delta)).upper()
    residual=bound.upper(inverse["record"]["primal_residual_inf"])
    x_arb=[observe.ez(p) for p in x]
    x_norm=observe.bounds(x_arb)
    state_error=(k0*(residual+delta*x_norm)).upper()
    force_bound=max(abs(b[int(i),1]).upper() for i in left)
    k_lower=((max(abs(v).lower() for v in x_arb)-state_error)/force_bound).lower()
    if not k_lower>0:
        raise ValueError("Ideal state did not supply an inverse lower bound")
    st={i:(a,b) for i,a,b in topo.release}
    row0=16256
    tests=[]
    for col in (row0,int(mirrors[row0]),8064,8127,0,row0-N):
        a,d=paired_coefficient(q,normal,closed,st,row0,col)
        w=a+d
        tests.append(dict(row=row0,column=col,static=observe.rz(a),age=observe.rz(d),whole=observe.rz(w),
                          abs_lower=str(abs(w).lower()),abs_upper=str(abs(w).upper())))
    a,d=paired_coefficient(q,normal,closed,st,row0,row0)
    c,e=paired_coefficient(q,normal,closed,st,row0,int(mirrors[row0]))
    witness=abs(a+d+c+e).lower()
    lower_product=(k_lower*witness).lower()
    if not lower_product>1:
        raise ValueError("The exact norm probe did not reject the scalar Neumann condition")
    q_ideal=ideal[rows]
    q_core=positive[rows]
    av=dual_phase.bounded_product(q_ideal,full)
    bv=dual_phase.bounded_product(q_core,full)
    result=[]
    folded0=q_ideal[:,left]+q_ideal[:,right]
    foldedp=q_core[:,left]+q_core[:,right]
    representative=np.empty(SIZE,dtype=np.int64)
    representative[left]=representative[right]=np.arange(left.size)
    for i,row in enumerate(rows.tolist()):
        h=bv[i]-av[i]
        own=representative[row]
        scale=foldedp[i,own]/folded0[i,own]
        col_lab=int(np.argmax(np.abs(foldedp[i]/scale-folded0[i])))
        a,b=int(left[col_lab]),int(right[col_lab])
        meaning=observe.ez(scale)
        core=(observe.ez(q_core[i,a])+observe.ez(q_core[i,b]))/meaning
        zero=observe.ez(q_ideal[i,a])+observe.ez(q_ideal[i,b])
        scaled_error=(old[row]+plus[row]/abs(meaning).lower()).upper()
        scaled_lower=max(arb(0),(abs(core-zero).lower()-scaled_error).lower())
        rem=(old[row]+plus[row]).upper()
        tile=max_delta_bound(q_core[i:i+1],q_ideal[i:i+1])
        margin=(rem*x_norm+(tile+rem)*state_error).upper()
        result.append(dict(original_row=row,mirror=int(mirrors[row]),core_archive_continuum_l1_upper=str(plus[row]),
                           ideal_archive_continuum_l1_upper=str(old[row]),
                           core_delta_row_l1_upper=str((tile+rem).upper()),
                           field_diagonal_ratio=observe.rz(meaning),
                           diagonal_rescaling_single_original_pair=[a,b],
                           diagonal_rescaling_coefficient_delta_lower=str(scaled_lower),
                           diagonal_rescaling_neumann_factor_lower=str((k_lower*scaled_lower).lower()),
                           ideal_circulation_core_forcing_center=observe.rz(h),
                           ideal_circulation_core_forcing_error=str(margin),
                           ideal_circulation_core_forcing_abs_upper=str((abs(h).upper()+margin).upper())))
    print(json.dumps(dict(case=[5,M,N],core_m=str(EPS),case_velocity_mps=20,closed_length_m=128,retained_age_s=6.4,
                          ideal_archive_sha256=archive["raw_sha256"],positive_measured_representatives=reps,
                          enclosed_original_rows=len(rows),released_columns=te.size,full_columns=SIZE,
                          local_unit_rhs_ideal_inverse_lower=str(k_lower),ideal_inverse_original_even_upper=str(k0),
                          ideal_primal_state_error_upper=str(state_error),
                          folded_core_single_coefficient_lower=str(witness),
                          exact_unweighted_neumann_factor_lower=str(lower_product),
                          independently_contracted_coefficients=tests,
                          positive_direct_row_checks=check,sampled_full_rows=result,
                          elapsed_seconds=monotonic()-start,aggregate_sample_rss_kib=static_sweep.sample_process_rss()),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    main(a.repo,a.root)
