"""Certify the archived inverse action with even/odd exact two-limb products."""
import argparse
from ctypes import CDLL
from hashlib import file_digest,sha256
import json
import math
from pathlib import Path
import resource
import sys
from time import monotonic

from flint import acb_mat,arb,ctx
import numpy as np
from scipy.linalg import inv

ctx.prec=96

BASE=Path('docs/verification/IM-03/vmulti-harmonic-v1')
Q48_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'
CANDIDATE_SHA='1384db7ee392c273498688e16617d0c81fd147f44a08a0df0c5fcba69c2e8931'
LOAD_SHA='8026aa60fac00a1075a2095956d063e35fa81224dc5dba20c535afbfe78e464b'
BASE_BITS=19
WORD_BITS=2*BASE_BITS
TILE=192
LIMIT=2**53
POS=np.inf
NEG=-np.inf
U=arb(1)/2**53
FLOOR=arb(1)/2**1022


def binary64_environment():
    limits=np.finfo(np.float64)
    if limits.nmant!=52 or CDLL(None).fegetround()!=0:
        raise ValueError('The proof requires IEEE binary64 rounded to nearest')
    if not np.multiply(np.float64(limits.tiny),np.float64(0.5))>0:
        raise ValueError('The runtime flushes expected subnormal operations')


def upper(value):
    return str(value.upper())


def positive_row_upper(values):
    if not np.isfinite(values).all() or (values<0).any():
        raise ValueError('Unresolved positive row sum')
    count=values.shape[1]
    if count>=2**20:
        raise ValueError('Row sum extent exceeds its rounding proof')
    approx=float(np.max(np.add.reduce(values,axis=1)))
    return ((arb(approx)+count*FLOOR)/(1-count*U)).upper()


def abs1_upper(r_bound,i_bound):
    return np.nextafter(r_bound+i_bound,POS)


def directed_combination(a,terms):
    center=a.copy()
    lo=a.copy()
    hi=a.copy()
    for b in terms:
        center+=b
        lo=np.nextafter(lo+b,NEG)
        hi=np.nextafter(hi+b,POS)
    return center/2,np.nextafter(lo/2,NEG),np.nextafter(hi/2,POS)


def split_q48(raw,ids,alt,sign):
    size=len(ids)
    formed=np.empty((size,size),dtype=np.complex128,order='F')
    error=arb(0)
    symmetry=arb(0)
    for i in range(0,size,64):
        s=slice(i,min(i+64,size))
        a,b=ids[s],alt[s]
        ll=raw[np.ix_(a,ids)]
        rr=raw[np.ix_(b,alt)]
        lr=raw[np.ix_(a,alt)]
        rl=raw[np.ix_(b,ids)]
        rc,rlo,rhi=directed_combination(ll.real,(rr.real,sign*lr.real,sign*rl.real))
        ic,ilo,ihi=directed_combination(ll.imag,(rr.imag,sign*lr.imag,sign*rl.imag))
        formed[s].real=rc
        formed[s].imag=ic
        re=np.maximum(np.nextafter(rc-rlo,POS),np.nextafter(rhi-rc,POS))
        im=np.maximum(np.nextafter(ic-ilo,POS),np.nextafter(ihi-ic,POS))
        error=max(error,positive_row_upper(abs1_upper(re,im)))
        if sign==1:
            # |T| is mirror invariant; the left representative includes all full columns.
            left=half_difference_abs(ll,rr)
            right=half_difference_abs(lr,rl)
            both=np.concatenate([left,right],axis=1)
            symmetry=max(symmetry,positive_row_upper(both))
    return formed,error,symmetry


def half_difference_abs(a,b):
    _,rlo,rhi=directed_combination(a.real,(-b.real,))
    _,ilo,ihi=directed_combination(a.imag,(-b.imag,))
    return abs1_upper(np.maximum(np.abs(rlo),np.abs(rhi)),np.maximum(np.abs(ilo),np.abs(ihi)))


def quantize(values):
    biggest=max(float(np.max(np.abs(values.real))),float(np.max(np.abs(values.imag))))
    shift=WORD_BITS-math.frexp(biggest)[1] if biggest else 0
    if not 0<=shift<900 or not math.isfinite(biggest):
        raise ValueError('Unresolved two-limb scale')
    parts=[]
    for axis in (values.real,values.imag):
        integers=np.rint(np.ldexp(axis,shift))
        if not np.isfinite(integers).all() or np.max(np.abs(integers))>2**WORD_BITS:
            raise ValueError('Two-limb word overflow')
        parts.append(integers.astype(np.int64))
    return shift,parts


def digits(parts):
    base=2**BASE_BITS
    hr,hi=((p+base//2)//base for p in parts)
    lr=parts[0]-base*hr
    li=parts[1]-base*hi
    return [(p.astype(np.float64),q.astype(np.float64),(p+q).astype(np.float64))
            for p,q in ((lr,li),(hr,hi))]


def from_quantized_norm(shift,parts):
    # 2*4096*2**38 fits int64 exactly.
    exact=int(np.max(np.sum(np.abs(parts[0])+np.abs(parts[1]),axis=1)))
    return arb(exact)*(arb(2)**(-shift))


def exact_product(left,right,bound_log):
    n=left[0].shape[1]
    products=[]
    caps=[]
    for a,b in zip(left,right,strict=True):
        cap=n*int(np.max(np.abs(a)))*int(np.max(np.abs(b)))
        if cap>=LIMIT:
            raise ValueError('A two-limb real accumulation could round')
        caps.append(cap)
        result=a@b
        if not np.isfinite(result).all() or np.max(np.abs(result))>cap or not np.all(np.trunc(result)==result):
            raise ValueError('Non-integer or out-of-range product')
        i,j=result.shape[0]-1,result.shape[1]//2
        probe=int(a[i].astype(np.int64)@b[:,j].astype(np.int64))
        if float(probe)!=result[i,j]:
            raise ValueError('Exact independent integer-dot sample failed')
        products.append(result)
    if sum(caps)>=LIMIT:
        raise ValueError('Exact complex recombination could round')
    bound_log[0]=max(bound_log[0],sum(caps))
    rr,ii,ss=products
    return rr-ii,(ss-rr)-ii


def subtract_piece(lo,hi,part,shift):
    if not -900<shift<900:
        raise ValueError('Scaled integer product outside safe exponent range')
    exact=np.ldexp(part,shift)
    if not np.isfinite(exact).all():
        raise ValueError('Scaled integer product not finite')
    return np.nextafter(lo-exact,NEG),np.nextafter(hi-exact,POS)


def quantized_defect(q_b,q_s):
    shift_b,b=q_b
    shift_s,s=q_s
    n=len(b[0])
    right=digits(s)
    best=arb(0)
    cap=[0]
    for i in range(0,n,TILE):
        j=min(i+TILE,n)
        left=digits([v[i:j] for v in b])
        diagonal=np.zeros((j-i,n),dtype=np.float64)
        diagonal[np.arange(j-i),np.arange(i,j)]=1
        rl,rh=diagonal.copy(),diagonal
        il,ih=np.zeros_like(diagonal),np.zeros_like(diagonal)
        for s_idx,l in enumerate(left):
            for t_idx,r in enumerate(right):
                re,im=exact_product(l,r,cap)
                exponent=BASE_BITS*(s_idx+t_idx)-shift_b-shift_s
                rl,rh=subtract_piece(rl,rh,re,exponent)
                il,ih=subtract_piece(il,ih,im,exponent)
        m=positive_row_upper(abs1_upper(np.maximum(np.abs(rl),np.abs(rh)),np.maximum(np.abs(il),np.abs(ih))))
        best=max(best,m)
    return best,cap[0]


def certificate(s,epsilon,override=None):
    started=monotonic()
    q_s=quantize(s)
    n=s.shape[0]
    # Two components, each rounded to within half a scaled integer step.
    quota=(n*arb(2)**(-q_s[0])+FLOOR*n).upper()
    approximate=inv(s,overwrite_a=True,check_finite=False) if override is None else override
    q_b=quantize(approximate)
    approx_seconds=monotonic()-started
    start=monotonic()
    approximate_norm=from_quantized_norm(*q_b).upper()
    raw_defect,exact_cap=quantized_defect(q_b,q_s)
    eta=(raw_defect+approximate_norm*(quota+epsilon)).upper()
    bound=(approximate_norm/(1-eta)).upper() if eta<1 else None
    return bound,dict(approximate_inverse_seconds=approx_seconds,verification_seconds=monotonic()-start,
                      input_integer_quantization_upper=upper(quota),
                      input_projection_roundoff_upper=upper(epsilon),
                      quantized_preconditioner_norm_inf_upper=upper(approximate_norm),
                      max_exact_integer_recombination_sum_cap=exact_cap,
                      exact_quantized_defect_inf_upper=upper(raw_defect),original_defect_inf_upper=upper(eta),
                      inverse_bound_inf_upper=upper(bound) if bound is not None else None)


def controls():
    values=np.array([[1+1j,4-2j],[2+1j,1+3j]],dtype=np.complex128)
    bounded,proof=certificate(values.copy(),arb(0))
    actual=acb_mat(2,2,[complex(z) for z in values.flat]).inv()
    observed=max(sum(abs(actual[i,j]) for j in range(2)).upper() for i in range(2))
    if bounded is None or not bounded>=observed:
        raise ValueError('Exact complex inverse control failed')
    rejected,_=certificate(values.copy(),arb(0),override=np.zeros_like(values))
    if rejected is not None:
        raise ValueError('The zero preconditioner passed')
    return dict(non_diagonally_dominant_complex_matrix=True,
                validated_inverse_bound=upper(bounded),direct_Arb_inverse_norm=upper(observed),
                zero_preconditioner_rejected=True,integer_recombination_cap=proof['max_exact_integer_recombination_sum_cap'])


def finite_observable(repo,bound):
    folder=repo/BASE/'observable-dual-phase-pilot-v1'
    prior_manifest=json.loads((folder/'manifest.json').read_bytes())
    expected=next(x['sha256'] for x in prior_manifest['artifacts'] if x['file']=='m32.json')
    raw=(folder/'m32.json').read_bytes()
    if expected!=sha256(raw).hexdigest():
        raise ValueError('Wrong residual evidence')
    residual=json.loads(raw)
    if residual['original_rows']!=8192:
        raise ValueError('Mismatched original RHS evidence')
    reference=(repo/BASE/'horizontal-joint-extension-v1/d0-m32-n128.json').read_bytes()
    if sha256(reference).hexdigest()!=LOAD_SHA:
        raise ValueError('Wrong saved observable')
    load_pair=json.loads(reference)['loads'][1][1][1]
    magnitude=(arb(load_pair[0])*arb(load_pair[0])+arb(load_pair[1])*arb(load_pair[1])).sqrt().lower()
    w=lambda key:arb(residual[key]).upper()
    defect=(w('residual_norminf')*w('dual_defect_norm1')*bound).upper()
    delta=(w('nominal_load_gap')+w('dual_residual_action')+defect).upper()
    radius=(magnitude*(arb(36008)*arb.pi()/180_000_000).sin()).lower()
    return dict(original_reused_residual_sha256=expected,
                tail_My_finite_observation_bridge_upper=upper(delta),dual_correction_upper=upper(defect),
                radius_for_local_0_036008_degrees_lower=str(radius),
                stored_binary_matrix_phase_upper_deg=upper((delta/magnitude).asin()*180/arb.pi()),
                stored_binary_matrix_budget_fraction_upper=upper(delta/radius))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    parser.add_argument('matrix',type=Path)
    parser.add_argument('--size',type=int,choices=(256,512,1024,4096),default=4096)
    args=parser.parse_args()
    started=monotonic()
    binary64_environment()
    local=controls()
    with args.matrix.open('rb') as stream:
        if file_digest(stream,'sha256').hexdigest()!=Q48_SHA:
            raise ValueError('Wrong archived original matrix bytes')
    raw=np.load(args.matrix,mmap_mode='r',allow_pickle=False)
    if raw.dtype!=np.complex128 or raw.shape!=(8192,8192):
        raise ValueError('Wrong original matrix shape')
    rows=np.arange(8192).reshape(-1,128)
    ids=rows[:,:64].ravel()[:args.size]
    alt=rows[:,64:][:,::-1].ravel()[:args.size]
    bounds=[]
    blocks=[]
    perturb=None
    for sign in (1,-1):
        start=monotonic()
        s,error,part=split_q48(raw,ids,alt,sign)
        if sign==1:
            perturb=part
        formed=monotonic()-start
        bound,details=certificate(s,error)
        del s
        bounds.append(bound)
        blocks.append(dict(block='even' if sign==1 else 'odd',formation_seconds=formed,**details))
        print(blocks[-1],file=sys.stderr,flush=True)
    kappa=None
    sym=None
    eta=None
    if all(k is not None for k in bounds):
        sym=sum(bounds).upper()
        eta=(sym*perturb).upper()
        if eta<1:
            kappa=(sym/(1-eta)).upper()
    scope=('Exact stored finite Q48 matrix only. No continuous age integration or full physical validation.'
           if args.size==4096 else 'Principal submatrix of stored Q48 only.')
    result=dict(scope=scope,
                matrix_sha256=Q48_SHA,original_size=args.size*2,block_size=args.size,
                negative_and_analytic_controls=local,blocks=blocks,
                symmetry_breaking_inf_upper=upper(perturb),
                mirror_average_inverse_norm_upper=upper(sym) if sym is not None else None,
                mirror_perturbation_contraction_upper=upper(eta) if eta is not None else None,
                exact_original_Q48_inverse_norm_inf_upper=upper(kappa) if kappa is not None else None,
                whole_original_observable=finite_observable(args.repo,kappa) if kappa is not None and args.size==4096 else None,
                elapsed_seconds=monotonic()-started,
                peak_RSS_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
