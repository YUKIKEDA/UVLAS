"""Exact segmented dots and full M64 parity inverse certificates."""
import argparse
from hashlib import file_digest, sha256
import json
import math
from pathlib import Path
import resource
from time import monotonic

from flint import arb
import numpy as np
from scipy.linalg import inv

import verified_inverse_bound as proof
from inverse_probe import M64_SHA

INNER=4096
SIZE=16384


def archive(path):
    proof.binary64_environment()
    with path.open("rb") as f:
        if file_digest(f,"sha256").hexdigest()!=M64_SHA:
            raise ValueError("Different M64 archive")
    matrix=np.load(path,mmap_mode="r",allow_pickle=False)
    if matrix.shape!=(SIZE,SIZE) or matrix.dtype!=np.complex128:
        raise ValueError("M64 archive shape mismatch")
    reps=np.array([k*128+j for k in range(128) for j in range(64)])
    mirrors=(reps//128)*128+127-reps%128
    return matrix,reps,mirrors


def pieces(left,right,cap):
    for begin in range(0,left[0].shape[1],INNER):
        t=slice(begin,begin+INNER)
        yield proof.exact_product(tuple(x[:,t] for x in left),
                                  tuple(x[t,:] for x in right),cap)


def integer_check(left,right):
    cap=[0]
    actual=list(pieces(left,right,cap))
    real=sum(x.astype(np.int64) for x,_ in actual)
    imag=sum(y.astype(np.int64) for _,y in actual)
    a,b=left[:2]
    c,d=right[:2]
    A,B,C,D=(m.astype(np.int64) for m in (a,b,c,d))
    exp_real=A@C-B@D
    exp_imag=A@D+B@C
    if not np.array_equal(real,exp_real) or not np.array_equal(imag,exp_imag):
        raise ValueError("Split exact product differs from independent full int64 product")
    return cap[0],sha256(real.astype("<i8",copy=False).tobytes()+
                        imag.astype("<i8",copy=False).tobytes()).hexdigest()


def probe(raw,rows,mirror):
    chosen=np.arange(0,8192,512)
    a=rows[chosen]
    b=mirror[chosen]
    ll=raw[np.ix_(a,rows)]
    rr=raw[np.ix_(b,mirror)]
    lr=raw[np.ix_(a,mirror)]
    rl=raw[np.ix_(b,rows)]
    # A rectangular real matrix-derived strip exercises the same quantized operation.
    formed=(ll+rr+lr+rl)/2
    qb=proof.quantize(formed)[1]
    qs=proof.quantize(formed.T)[1]
    normal=[]
    for l in proof.digits(qb):
        for r in proof.digits(qs):
            normal.append(integer_check(l,r))
    # Deliberately use magnitudes high enough that the generic unsplit
    # recombination bound fails. An odd product exposes loss of integer bits.
    mx=2**19-1
    a=np.full((2,8192),mx,dtype=np.float64)
    b=np.full((2,8192),mx-2,dtype=np.float64)
    c=np.full((8192,3),mx-4,dtype=np.float64)
    d=np.full((8192,3),mx-6,dtype=np.float64)
    a[0,0]-=1
    L=(a,b,a+b)
    R=(c,d,c+d)
    cap,digest=integer_check(L,R)
    coarse_rejected=False
    try:
        proof.exact_product(L,R,[0])
    except ValueError:
        coarse_rejected=True
    if not coarse_rejected:
        raise ValueError("Unsplit integer stress control was accepted")
    return dict(normal_checks=[dict(cap=c,sha256=h) for c,h in normal],
                split_stress_cap=cap,split_stress_sha256=digest,unsplit_negative_control=True)


def defect(q_b,q_s):
    shift_b,b=q_b
    shift_s,s=q_s
    n=len(b[0])
    right=proof.digits(s)
    best=arb(0)
    cap=[0]
    for i in range(0,n,proof.TILE):
        j=min(i+proof.TILE,n)
        left=proof.digits([v[i:j] for v in b])
        diagonal=np.zeros((j-i,n),dtype=np.float64)
        diagonal[np.arange(j-i),np.arange(i,j)]=1
        rl,rh=diagonal.copy(),diagonal
        il,ih=np.zeros_like(diagonal),np.zeros_like(diagonal)
        for l_id,left_limb in enumerate(left):
            for r_id,right_limb in enumerate(right):
                exponent=proof.BASE_BITS*(l_id+r_id)-shift_b-shift_s
                for real,imag in pieces(left_limb,right_limb,cap):
                    rl,rh=proof.subtract_piece(rl,rh,real,exponent)
                    il,ih=proof.subtract_piece(il,ih,imag,exponent)
        val=proof.positive_row_upper(proof.abs1_upper(
            np.maximum(np.abs(rl),np.abs(rh)),np.maximum(np.abs(il),np.abs(ih))))
        best=max(best,val)
        if i% (proof.TILE*4)==0:
            _,rss=mem_status()
            print(f"defect rows {j}/{n}, RSS {rss} KiB",flush=True,file=__import__("sys").stderr)
            if rss>14*1024**2:
                raise ValueError("M64 inverse RSS limit exceeded")
    return best,cap[0]


def mem_status():
    meminfo=Path("/proc/meminfo").read_text()
    status=Path("/proc/self/status").read_text()
    m=int(next(line for line in meminfo.splitlines() if line.startswith("MemAvailable:")).split()[1])
    t=int(next(line for line in status.splitlines() if line.startswith("VmRSS:")).split()[1])
    return m,t


def certify(raw,rows,mirrors,sign):
    start=monotonic()
    print(f"begin projection {sign}",flush=True,file=__import__("sys").stderr)
    formed,formation,skew=proof.split_q48(raw,rows,mirrors,sign)
    q_s=proof.quantize(formed)
    quota=(len(rows)*arb(2)**(-q_s[0])+proof.FLOOR*len(rows)).upper()
    formed_at=monotonic()
    print(f"begin inverse {sign}, RSS {mem_status()[1]} KiB",flush=True,file=__import__("sys").stderr)
    approx=inv(formed,overwrite_a=True,check_finite=False)
    del formed
    q_b=proof.quantize(approx)
    del approx
    inv_at=monotonic()
    norm=proof.from_quantized_norm(*q_b).upper()
    raw_defect,cap=defect(q_b,q_s)
    eta=(raw_defect+norm*(quota+formation)).upper()
    if not eta<1:
        raise ValueError("M64 parity inverse defect did not pass")
    return dict(sign=sign,n=len(rows),source_sha256=M64_SHA,inner_block=INNER,
                ordinary_inverse_quantized_norm_upper=str(norm),eta_upper=str(eta),
                projection_to_parity_roundoff_upper=str(formation),
                quantization_upper=str(quota),archive_mirror_defect_upper=str(skew.upper()),
                quantized_defect_upper=str(raw_defect),capped_integer_sum=cap,
                inverse_norm_upper=str((norm/(1-eta)).upper()),
                setup_seconds=formed_at-start,approximate_inverse_seconds=inv_at-formed_at,
                defect_seconds=monotonic()-inv_at,
                peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main(args):
    raw,rows,mirrors=archive(args.matrix)
    if args.mode=="probe":
        print(json.dumps(probe(raw,rows,mirrors),indent=2))
    else:
        if mem_status()[0]<12*1024**2:
            raise ValueError("M64 inverse needs at least 12 GiB MemAvailable to start")
        result=certify(raw,rows,mirrors,1 if args.mode=="even" else -1)
        print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("matrix",type=Path)
    p.add_argument("mode",choices=["probe","even","odd"])
    main(p.parse_args())
