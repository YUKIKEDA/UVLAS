"""Certify one even harmonic observable from representative original rows."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

from flint import acb,arb
import numpy as np
from scipy.linalg import get_lapack_funcs,lu_factor,lu_solve

import certify_dihedral as geometry
import certify_phase as phase
import combine_positive as bound
import dual_phase
import m64_split_inverse as inverse
import positive_observations as observe
import verified_inverse_bound as proof


def ids(m,n):
    pairs=np.arange(2*m*n).reshape(-1,n)
    return pairs[:,:n//2].ravel(),pairs[:,n//2:][:,::-1].ravel()


class EvenMatrix:
    """Return Binary64 sums of the two original coefficient words."""
    def __init__(self,raw,left,right,full):
        self.raw=raw
        self.left=left
        self.right=right
        self.storage=left if full else np.arange(len(left))
        self.shape=(len(left),len(left))

    def original(self,rows,columns):
        return self.raw[np.ix_(self.storage[rows],columns)]

    def __getitem__(self,key):
        i,j=key if isinstance(key,tuple) else (key,slice(None))
        return self.original(i,self.left[j])+self.original(i,self.right[j])


def fill(view):
    size=view.shape[0]
    even=np.empty(view.shape,dtype=np.complex128,order="F")
    rounding=arb(0)
    for i in range(0,size,64):
        spot=slice(i,min(i+64,size))
        tile=view[spot]
        even[spot]=tile
        def cell(a):
            return np.maximum(np.nextafter(a,np.inf)-a,a-np.nextafter(a,-np.inf))
        rounding=max(rounding,proof.positive_row_upper(proof.abs1_upper(cell(tile.real),cell(tile.imag))))
    return even,rounding


def finite_shape(data,left,right):
    _,_,_,_,rhs,l,*_=data
    b=[rhs[int(i),1] for i in left]
    load=[2*l[3,int(i)] for i in left]
    for i,j,a,c in zip(left,right,b,load,strict=True):
        if not (a-rhs[int(j),1]).contains(0) or not (c-2*l[3,int(j)]).contains(0):
            raise ValueError("Main pitch and tail My must have exact even ownership")
    return b,load,rhs,l


def centers(v):
    return np.array([complex(float(z.real.mid()),float(z.imag.mid())) for z in v])


def certify(view,b,l):
    began=monotonic()
    a,fold=fill(view)
    size=len(b)
    q_s=proof.quantize(a)
    shift=q_s[0]
    factor,pivot=lu_factor(a,overwrite_a=True,check_finite=False)
    x=lu_solve((factor,pivot),centers(b),check_finite=False)
    z=lu_solve((factor,pivot),centers(l),trans=1,check_finite=False)
    del a
    getri,getri_lwork=get_lapack_funcs(("getri","getri_lwork"),(factor,))
    capacity,info=getri_lwork(size)
    if info:
        raise ValueError("Could not size exact-parity inverse factorization")
    approx,info=getri(factor,pivot,lwork=int(capacity.real*1.01),overwrite_lu=True)
    if info:
        raise ValueError("Could not invert the even approximation")
    q_b=proof.quantize(approx)
    del approx,factor
    norm=proof.from_quantized_norm(*q_b).upper()
    inverse_begin=monotonic()
    defect,cap=inverse.defect(q_b,q_s)
    del q_b,q_s
    quota=(size*arb(2)**(-shift)+proof.FLOOR*size).upper()
    eta=(defect+norm*quota).upper()
    if not eta<1:
        raise ValueError("Even archived inverse defect does not pass")
    k=(norm/(1-eta)).upper()
    residual=[a-v for a,v in zip(b,dual_phase.bounded_product(view,x),strict=True)]
    dagger=[a-v for a,v in zip(l,dual_phase.bounded_product(view,z,True),strict=True)]
    xa=[observe.ez(v) for v in x]
    za=[observe.ez(v) for v in z]
    correction=sum(v*a for v,a in zip(za,residual,strict=True))
    center=sum(v*a for v,a in zip(l,xa,strict=True))+correction
    record=dict(wing_quantity="tail_My",drive="main-pitch",corrected_frozen=observe.rz(center),
                primal_residual_inf=str(observe.bounds(residual)),dual_residual_l1=str(observe.l1(dagger)),
                gamma_inf=str(observe.bounds(xa)),dual_l1=str(observe.l1(za)))
    receipt=dict(fold_rounding_l1_upper=str(fold),archive_inverse_bound=str(k),inverse_eta=str(eta),
                 exact_integer_cap=cap,primal_and_dual_sha256=sha256(
                     x.astype("<c16",copy=False).tobytes()+z.astype("<c16",copy=False).tobytes()).hexdigest(),
                 record=record,total_seconds=monotonic()-began,
                 inverse_and_residual_seconds=monotonic()-inverse_begin,
                 peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
    return k,fold,x,z,receipt


def mirrored_full_defect(raw,left,right):
    permutation=np.empty(raw.shape[0],dtype=np.int64)
    permutation[left],permutation[right]=right,left
    out=arb(0)
    for i in range(0,len(left),64):
        rows=slice(i,min(i+64,len(left)))
        direct=raw[right[rows]]
        reflected=raw[np.ix_(left[rows],permutation)]
        error=direct-reflected
        width=proof.abs1_upper(np.nextafter(np.abs(error.real),np.inf),
                               np.nextafter(np.abs(error.imag),np.inf))
        out=max(out,proof.positive_row_upper(width))
    return out



def independent_extended_dot(matrix,vector,transpose=False):
    wide=np.finfo(np.longdouble)
    if wide.nmant<63:
        raise ValueError("Independent full-row control needs an extended accumulator")
    values=[a.astype(np.longdouble) for a in (vector.real,vector.imag)]
    mult=16*len(vector)*np.longdouble(2)**(-wide.nmant-1)
    floor=16*len(vector)*wide.tiny
    output=[]
    for begin in range(0,len(vector),64):
        r=slice(begin,min(begin+64,len(vector)))
        tile=matrix[:,r].T.copy() if transpose else matrix[r]
        parts=[]
        for a,b in ((tile.real,values[0]),(tile.imag,values[1]),
                    (tile.real,values[1]),(tile.imag,values[0])):
            terms=a.astype(np.longdouble)*b
            approximate=np.add.reduce(terms,axis=1)
            accumulated=np.add.reduce(np.abs(terms),axis=1)
            errors=np.nextafter(np.nextafter(accumulated*mult,np.inf)+floor,np.inf)
            converted=approximate.astype(np.float64)
            cell=np.maximum(np.nextafter(converted,np.inf)-converted,
                            converted-np.nextafter(converted,-np.inf))
            width=np.nextafter(np.nextafter(errors.astype(np.float64),np.inf)+cell,np.inf)
            if not np.isfinite(width).all() or not np.isfinite(converted).all():
                raise ValueError("Extended residual control exceeded finite range")
            parts.append([arb(float(x),float(e)) for x,e in zip(converted,width,strict=True)])
        output.extend(acb(a-b,c+d) for a,b,c,d in zip(*parts,strict=True))
    return output


def verification_with_full(raw,b,l,x,z,left,right,fold,reflection,record):
    xx=np.zeros(len(left)*2,dtype=np.complex128)
    zz=np.zeros_like(xx)
    xx[left]=xx[right]=x
    zz[left]=zz[right]=z/2
    p=[b[i,1]-v for i,v in enumerate(independent_extended_dot(raw,xx))]
    d=[l[3,i]-v for i,v in enumerate(independent_extended_dot(raw,zz,True))]
    mp,md=observe.bounds(p),observe.l1(d)
    # The documented sum bounds the error of archive reconstruction. The
    # independent outward dot used here has its own rounding inflation.
    allowance=(fold+reflection).upper()
    xp=(bound.upper(record["primal_residual_inf"])+allowance*bound.upper(record["gamma_inf"])).upper()
    zp=(bound.upper(record["dual_residual_l1"])+allowance*bound.upper(record["dual_l1"])).upper()
    if not mp<=xp or not md<=zp:
        raise ValueError(f"Independent full residual not contained: {mp}, {xp}, {md}, {zp}")
    return dict(full_original_primal_upper=str(mp),half_bridge_primal_upper=str(xp),
                full_original_dual_upper=str(md),half_bridge_dual_upper=str(zp),
                checked_original_rows=len(xx),checked_original_cols=len(zz),independent_accumulator_mantissa=64)


def main(repo,archive,summary):
    card=bound.read(archive/"archive.json")
    p=bound.read(summary)
    if card["case"]!=[5,32,128] or p["archive_sha256"]!=card["raw_sha256"] or not p["full"]:
        raise ValueError("M32 proof and full numerical archive must have a common owner")
    m,n=32,128
    observe.SIZE=2*m*n
    left,right=ids(m,n)
    raw=observe.raw(archive/"q-positive-48.npy",card["raw_sha256"])
    proof.binary64_environment()
    geometry_data=geometry.geometry(repo,m,n)
    b,l,original_b,original_l=finite_shape(geometry_data,left,right)
    reflection=mirrored_full_defect(raw,left,right)
    k,f,x,z,receipt=certify(EvenMatrix(raw,left,right,True),b,l)
    original=verification_with_full(raw,original_b,original_l,x,z,left,right,f,reflection,receipt["record"])
    delta=(bound.upper(p["operator_delta_upper"])+f).upper()
    center,radius=bound.observation(receipt["record"],k,delta)
    print(json.dumps(dict(case=card["case"],full_archive_sha256=card["raw_sha256"],
                          original_mirror_l1_upper=str(reflection),reflection_probe=original,
                          finite_center=observe.rz(center),finite_radius=str(radius),receipt=receipt),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("archive",type=Path)
    p.add_argument("summary",type=Path)
    a=p.parse_args()
    main(a.repo,a.archive,a.summary)
