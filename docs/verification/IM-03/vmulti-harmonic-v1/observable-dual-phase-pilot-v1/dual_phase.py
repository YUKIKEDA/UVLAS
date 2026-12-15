"""One-output exact residual identity and archived-grid numerical experiment."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
from time import monotonic

import numpy as np
from flint import acb, acb_mat, arb

import certify_phase as phase


PHASE_LIMIT=arb(36008)/1_000_000


def selected(path):
    raw=path.read_bytes()
    record=json.loads(raw)
    load=record['loads'][1][1][1]
    return complex(*load), record['case'], sha256(raw).hexdigest()


def norm1(values):
    return sum(abs(x).upper() for x in values).upper()


def norminf(values):
    return max(abs(x).upper() for x in values)


def col(matrix,j):
    return acb_mat(matrix.nrows(),1,[matrix[i,j] for i in range(matrix.nrows())])


def row(matrix,i):
    return acb_mat(1,matrix.ncols(),[matrix[i,j] for j in range(matrix.ncols())])


def upper(x):
    return str(x.upper())


def exact_phase_primal_dual(a,b,l,x,z,saved):
    r=b-a*x
    d=l.transpose()-a.transpose()*z
    defect_start=monotonic()
    # One certified solve A^T u = d, with no inverse matrix.
    u=a.transpose().solve(d)
    correction_seconds=monotonic()-defect_start
    nominal=(l*x)[0,0]-saved
    primal_dual=(z.transpose()*r)[0,0]
    dual_defect=(u.transpose()*r)[0,0]
    load_radius=(abs(nominal)+abs(primal_dual)+abs(dual_defect)).upper()
    return dict(residual_norminf=upper(norminf(r.entries())),
                dual_defect_norm1=upper(norm1(d.entries())),
                dual_correction_norm1=upper(norm1(u.entries())),
                nominal_archive_gap=upper(abs(nominal)),
                dual_residual_action=upper(abs(primal_dual)),
                certified_dual_remainder=upper(abs(dual_defect)),
                load_radius=upper(load_radius), phase_deg=phase.radius_angular(load_radius,saved),
                interval_dual_correction_seconds=correction_seconds)


def wrong_dual_control():
    eps=arb(1)/2**40
    a=acb_mat(2,2,[1,0,0,eps])
    b=acb_mat(2,1,[0,eps])
    l=acb_mat(1,2,[1,1])
    x=acb_mat(2,1,[0,0])
    z=acb_mat(2,1,[1,0])
    r=b-a*x
    d=l.transpose()-a.transpose()*z
    omitted=(z.transpose()*r)[0,0]
    restored=((a.transpose().solve(d)).transpose()*r)[0,0]
    if not (omitted.is_zero() and (restored-1).contains(0) and abs(restored).lower()>arb('0.99')):
        raise ValueError('Dropped-dual-defect negative control failed')
    return dict(primal_residual=upper(norminf(r.entries())), omitted=upper(abs(omitted)),
                restored=upper(abs(restored)))


def small(repo):
    m,n=2,8
    start=monotonic()
    physical,closed,te,points=phase.geometry(m,n)
    a,_=phase.assemble(closed,te,points)
    assembly_seconds=monotonic()-start
    b=col(phase.inputs(points),1)
    l=row(phase.load_map(physical,m,n),3)
    import horizontal_wake
    ref,frozen=horizontal_wake.load_inputs(repo)
    wings,q,normal,old_rhs,panels=ref.received_context(0,m,n)
    ages=ref.age_partition(q,wings)
    sampled=ref.ring_projection(q,normal,panels,0).astype(np.complex128)
    wake=horizontal_wake.reduce_wake(ref)(q,normal,wings,0,ref.subdivide(ages,4),48)
    sampled[:,8:16]+=wake[:,:8]
    sampled[:,24:32]+=wake[:,8:]
    g=phase.ball_matrix(np.linalg.solve(sampled,old_rhs[:,1,None]))
    y=phase.ball_matrix(np.linalg.solve(sampled.T,phase.centered(l).T))
    archive=next(r for r in frozen['records'] if r['case']==[0,m,n])
    saved=acb(*archive['loads'][1][1][1])
    result=exact_phase_primal_dual(a,b,l,g,y,saved)
    if not result['phase_deg']<PHASE_LIMIT:
        raise ValueError('Observation-directed proof failed')
    result['phase_deg']=str(result['phase_deg'])
    # Same continuous coefficient balls, previous all-domain certificate for comparison.
    start=monotonic()
    b_inv=phase.ball_matrix(np.linalg.inv(sampled))
    eta,_,old=phase.certify(a,b,l,b_inv,g,acb_mat(1,1,[saved]))
    previous_seconds=monotonic()-start
    return dict(case=[0,m,n], observation='tail My/main-pitch', continuous_proof=result,
                prior_global_defect_upper=upper(eta), prior_global_certificate_phase_deg=upper(old[0][0]),
                prior_global_certificate_seconds=previous_seconds,
                continuous_assembly_seconds=assembly_seconds,
                negative=wrong_dual_control())


def outward_real_dot(rows,values):
    # Nearest Binary64, with no fused step. The separate products and any
    # reduction tree of <= n leaves are covered by 16 n u sum |rounded products|.
    # Add a separate absolute underflow allowance of 16 n * min_normal.
    k=values.size
    if not 0<k<=16_384 or rows.dtype!=np.float64 or values.dtype!=np.float64:
        raise ValueError('Outside binary64 reduction envelope')
    info=np.finfo(np.float64)
    if info.nmant!=52 or not info.tiny/2>0:
        raise ValueError('Unexpected binary64 environment')
    prod=rows*values
    approx=np.add.reduce(prod,axis=1)
    absolute=np.add.reduce(np.abs(prod),axis=1)
    error=np.nextafter(np.nextafter(absolute*(16*k*2.0**-53),np.inf)+16*k*info.tiny,np.inf)
    if not (np.isfinite(approx).all() and np.isfinite(error).all()):
        raise ValueError('Nonfinite dot')
    return [arb(float(c),float(e)) for c,e in zip(approx,error,strict=True)]


def bounded_product(matrix,vector,transpose=False):
    result=[]
    rows=matrix.shape[0]
    for i in range(0,rows,64):
        s=slice(i,min(i+64,rows))
        tile=matrix[:,s].T.copy(order='C') if transpose else matrix[s]
        rr=outward_real_dot(tile.real,vector.real)
        ii=outward_real_dot(tile.imag,vector.imag)
        ri=outward_real_dot(tile.real,vector.imag)
        ir=outward_real_dot(tile.imag,vector.real)
        result.extend(acb(a-b,c+d) for a,b,c,d in zip(rr,ii,ri,ir,strict=True))
    return result


def roundoff_control():
    # Severe cancellation plus subnormal products; the enclosure may be wide.
    tiny=np.finfo(np.float64).tiny
    mat=np.array([[1e15,1,-1e15,1],[tiny,tiny,-tiny,tiny]],dtype=np.float64)
    x=np.array([1.125,-1.5,1.125,0.5],dtype=np.float64)
    bounded=outward_real_dot(mat,x)
    for line,actual in zip(mat,bounded,strict=True):
        direct=sum(arb(float(t))*arb(float(y)) for t,y in zip(line,x,strict=True))
        if not actual.contains(direct):
            raise ValueError('Directed dot negative control failed')
    return True


def large(matrix_path,archive_path):
    from scipy.linalg import lu_factor,lu_solve
    saved,case,digest=selected(archive_path)
    s=acb(saved.real,saved.imag)
    d,m,n=case
    if d!=0 or n!=128 or m not in (16,32,64):
        raise ValueError('Bad horizontal fixed N128 grid')
    matrix=np.load(matrix_path,allow_pickle=False,mmap_mode='r')
    count=2*m*n
    if matrix.dtype!=np.complex128 or matrix.shape!=(count,count):
        raise ValueError('Wrong archived finite matrix')
    start=monotonic()
    physical,_,te,points=phase.geometry(m,n)
    b=col(phase.inputs(points),1)
    l=row(phase.load_map(physical,m,n),3)
    b0=phase.centered(b).ravel()
    l0=phase.centered(l).ravel()
    rows=np.arange(count).reshape(-1,n)
    left=rows[:,:n//2].ravel()
    right=rows[:,n//2:][:,::-1].ravel()
    even=np.empty((count//2,count//2),dtype=np.complex128,order='F')
    for i in range(0,left.size,64):
        block=slice(i,min(i+64,left.size))
        a,c=left[block],right[block]
        even[block,:]=(
            matrix[np.ix_(a,left)]+matrix[np.ix_(a,right)]
            +matrix[np.ix_(c,left)]+matrix[np.ix_(c,right)])/2
    preparation_seconds=monotonic()-start
    start=monotonic()
    f=lu_factor(even,overwrite_a=True)
    x0=lu_solve(f,(b0[left]+b0[right])/2)
    z0=lu_solve(f,l0[left]+l0[right],trans=1)
    del f,even
    x=np.empty(count,dtype=np.complex128)
    z=np.empty_like(x)
    x[left]=x[right]=x0
    z[left]=z[right]=z0/2
    solve_seconds=monotonic()-start
    start=monotonic()
    r=[b[i,0]-v for i,v in enumerate(bounded_product(matrix,x))]
    defect=[l[0,i]-v for i,v in enumerate(bounded_product(matrix,z,transpose=True))]
    x_exact=phase.ball_matrix(x[:,None])
    z_exact=phase.ball_matrix(z[:,None])
    nominal=(l*x_exact)[0,0]-s
    action=sum(z_exact[i,0]*v for i,v in enumerate(r))
    r_inf=norminf(r)
    d_one=norm1(defect)
    z_one=norm1(z_exact.entries())
    te_sum=norm1([x_exact[j,0] for j,_,_ in te])
    radius=(abs(s)*(PHASE_LIMIT*arb.pi()/180).sin()).lower()
    fixed=(abs(nominal)+abs(action)).upper()
    conditional=[]
    # Hypothetical uniform entrywise error only in wake columns.
    for epsilon in ('0','1e-10','1e-8','1e-6','1e-4'):
        e=arb(epsilon)
        remain=(radius-fixed-e*z_one*te_sum).lower()
        multiplier=(d_one+e*len(te)*z_one)*(r_inf+e*te_sum)
        k=(remain/multiplier).lower() if remain>0 else None
        conditional.append(dict(hypothetical_wake_entry_radius=epsilon,
                                largest_sufficient_kappa_lower=str(k) if k is not None else None))
    return dict(case=case, original_rows=count, even_candidate_rows=count//2,
                scope='Binary64 Q48 matrix residual enclosures; no inverse or continuous operator certificate',
                archive_load_sha256=digest, archive_matrix_bytes=matrix_path.stat().st_size,
                prep_seconds=preparation_seconds, factor_and_two_solves_seconds=solve_seconds,
                residual_and_bound_seconds=monotonic()-start,
                phase_disk_radius_nm=str(radius),
                residual_norminf=upper(r_inf), dual_defect_norm1=upper(d_one), dual_norm1=upper(z_one),
                represented_gamma_te_norm1=upper(te_sum), nominal_load_gap=upper(abs(nominal)),
                dual_residual_action=upper(abs(action)),
                inverse_sensitivity_required=conditional, rounding_control=roundoff_control(),
                peak_rss_KiB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    parser.add_argument('mode',choices=('small','large'))
    parser.add_argument('--matrix',type=Path)
    parser.add_argument('--archive',type=Path)
    args=parser.parse_args()
    result=small(args.repo) if args.mode=='small' else large(args.matrix,args.archive)
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
