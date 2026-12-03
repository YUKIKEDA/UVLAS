"""Independent closed-loop, continuous-age ball quadrature and force verification."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
from time import monotonic

import numpy as np
from flint import acb, acb_mat, arb, ctx

ctx.prec = 96
PI = arb.pi()
OMEGA = arb(8) / arb("1.114285714285714")
U = arb(20)
LENGTH = arb(128)
TERMINAL = LENGTH / U
RHO = arb(6) / 5
ORIGIN = arb(3) / 8
J = acb(0, 1)
TOL = arb("1e-17")
PHASE = arb(36008) / 10**6


def sub(a, b):
    return tuple(x-y for x,y in zip(a,b,strict=True))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def shift_x(p, shift):
    return p[0]+shift, p[1], p[2]


def quadrilateral(a, b, c, d):
    return a,b,c,d


def edges(panel):
    return zip(panel,panel[1:]+panel[:1],strict=True)


def project(q, a, b, analytic=False):
    left, right = sub(q,a),sub(q,b)
    near = acb(dot(left,left)).sqrt(analytic=analytic)
    far = acb(dot(right,right)).sqrt(analytic=analytic)
    cross_z = left[0]*right[1]-left[1]*right[0]
    return (cross_z*(near+far) / (near*far*(near*far+dot(left,right)))) / (4*PI)


def age_coefficient(q, left, right, *, eval_limit=30_000):
    far_right, far_left = shift_x(right,LENGTH),shift_x(left,LENGTH)
    terminal = project(q,far_right,far_left)
    def integrand(age, analytic):
        a,b = shift_x(left,age*U),shift_x(right,age*U)
        values = project(q,a,b,analytic) + project(q,b,far_right,analytic)
        values += project(q,far_left,a,analytic) + terminal
        return -J*OMEGA*(-J*OMEGA*age).exp()*values
    result = acb.integral(integrand, 0, TERMINAL, abs_tol=TOL, rel_tol=TOL,
                          eval_limit=eval_limit, depth_limit=40)
    if not result.is_finite() or abs(result-acb(result.real.mid(),result.imag.mid())).upper() >= arb("1e-13"):
        raise ValueError('Unresolved continuous age integral')
    return result


def wing(m,n,tail):
    chord = [(1-(PI*j/m).cos())/2 for j in range(m+1)]
    span_half = [(1-(PI*j/(n//2)).cos())/2 for j in range(n//2+1)]
    span = [s-1 for s in span_half] + span_half[1:]
    if any(not a<b for a,b in zip(span[:-1],span[1:],strict=True)):
        raise ValueError('Unknown orientation of horizontal geometry')
    ring = [(3*a+b)/4 for a,b in zip(chord[:-1],chord[1:],strict=True)] + [arb(1)]
    query = [(a+3*b)/4 for a,b in zip(chord[:-1],chord[1:],strict=True)]
    edge_span = arb(5)/2 if tail else arb(4)
    sweep = (PI*(20 if tail else 35)/180).tan()
    tip_taper = arb(3)/5 if tail else arb(9)/10
    root_chord = arb(1) if tail else arb(3)/2
    x0,z0 = (arb(5),arb(3)/5) if tail else (arb(0),arb(0))
    def coord(ch,y):
        radial=abs(y)
        return (x0+edge_span*radial*sweep+ch*(root_chord-tip_taper*radial),
                y*edge_span,z0)
    return [[coord(ch,y) for y in span] for ch in ring],[
        coord(ch,(y0+y1)/2) for ch in query for y0,y1 in zip(span[:-1],span[1:],strict=True)]


def geometry(m,n):
    wings, queries = zip(*(wing(m,n,t) for t in (False,True)), strict=True)
    physical = [quadrilateral(w[i][j],w[i][j+1],w[i+1][j+1],w[i+1][j])
                for w in wings for i in range(m) for j in range(n)]
    closed = [p if (i//n)%m!=m-1 else (p[0],p[1],shift_x(p[2],LENGTH),shift_x(p[3],LENGTH))
              for i,p in enumerate(physical)]
    segments = [( (wi*m+m-1)*n+j, wings[wi][-1][j],wings[wi][-1][j+1])
                for wi in range(2) for j in range(n)]
    points = queries[0]+queries[1]
    return physical, closed, segments, points


def assemble(closed, segments, points):
    dim = len(points)
    matrix, max_radius = acb_mat(dim,dim), arb(0)
    for i,q in enumerate(points):
        for j,p in enumerate(closed):
            matrix[i,j]=sum(project(q,a,b) for a,b in edges(p))
        for column,a,b in segments:
            value=age_coefficient(q,a,b)
            matrix[i,column]+=value
            radius=abs(value-acb(value.real.mid(),value.imag.mid())).upper()
            max_radius=max(max_radius,radius)
    return matrix, max_radius


def inputs(points):
    dim=len(points)
    rhs=acb_mat(dim,4)
    for row,q in enumerate(points):
        tail=row>=dim//2
        d=2*int(tail)
        pivot=arb(21)/4 if tail else ORIGIN
        rhs[row,d]=J*OMEGA
        rhs[row,d+1]=-(U+J*OMEGA*(q[0]-pivot))
    return rhs


def load_map(physical,m,n):
    out=acb_mat(4,len(physical))
    for j,p in enumerate(physical):
        col=2*(j//(m*n))
        conv=RHO*U*(p[1][1]-p[0][1])
        lever=(p[0][0]+p[1][0])/2-ORIGIN
        out[col,j]+=conv
        out[col+1,j]-=conv*lever
        if j//n%m:
            out[col,j-n]-=conv
            out[col+1,j-n]+=conv*lever
        for polygon in ((0,2,1),(0,3,2)):
            a,b,c=(p[i] for i in polygon)
            ab,ac=sub(b,a),sub(c,a)
            area=(ab[0]*ac[1]-ab[1]*ac[0])/2
            derivative=J*OMEGA*RHO*area
            out[col,j]+=derivative
            out[col+1,j]-=derivative*((a[0]+b[0]+c[0])/3-ORIGIN)
    return out


def ball_matrix(values):
    def exact(z):
        return acb(arb(float(z.real)),arb(float(z.imag)))
    return acb_mat(values.shape[0],values.shape[1],[exact(z) for z in values.flat])


def centered(values):
    return np.asarray([complex(float(z.real.mid()),float(z.imag.mid())) for z in values.entries()],
                      dtype=np.complex128).reshape(values.nrows(),values.ncols())


def infnorm(a):
    return max(sum(abs(a[i,j]).upper() for j in range(a.ncols())).upper() for i in range(a.nrows()))


def upper(x):
    return str(x.upper())


def radius_angular(error,center):
    den=abs(center).lower()
    if not error<den:
        raise ValueError('Unresolved load scale')
    return ((error/den).asin()*180/PI).upper()


def certify(matrix,rhs,loads,approx_inverse,approx_solution,archive):
    dim=matrix.nrows()
    identity=acb_mat(dim,dim)
    for i in range(dim):
        identity[i,i]=1
    eta=infnorm(identity-approx_inverse*matrix)
    if not eta<1:
        raise ValueError('No inverse-action certificate')
    residual=rhs-matrix*approx_solution
    preconditioned=approx_inverse*residual
    correction=loads*preconditioned
    nominal=loads*approx_solution-archive
    phase=[]
    for row in range(loads.nrows()):
        ell=sum(abs(loads[row,j]).upper() for j in range(dim)).upper()
        increments=[]
        for drive in range(rhs.ncols()):
            pb=max(abs(preconditioned[j,drive]).upper() for j in range(dim))
            # Direct correction and each remainder are both retained.
            e=(abs(nominal[row,drive]+correction[row,drive])+ell*eta*pb/(1-eta)).upper()
            increments.append(radius_angular(e,archive[row,drive]))
        phase.append(increments)
    return eta,infnorm(residual),phase


def separated_bound(eta, matrix, rhs, loads, inverse, solution, archive, sampled_a, sampled_b):
    components = (
        inverse*(sampled_b-sampled_a*solution),
        inverse*(rhs-sampled_b),
        inverse*((sampled_a-matrix)*solution),
    )
    observed = [loads*part for part in components]
    gaps = loads*solution-archive
    result = []
    for row in range(loads.nrows()):
        ell=sum(abs(loads[row,j]).upper() for j in range(matrix.nrows())).upper()
        for drive in range(rhs.ncols()):
            residual=sum(max(abs(part[j,drive]).upper() for j in range(matrix.nrows()))
                         for part in components)
            error=(abs(gaps[row,drive])+sum(abs(part[row,drive]) for part in observed)
                   +ell*eta*residual/(1-eta)).upper()
            result.append(radius_angular(error,archive[row,drive]))
    return max(result)


def check_reflection(matrix,rhs,loads,m,n):
    size=2*m*n
    mirror=lambda k: (k//n)*n+n-1-k%n
    left=[j for j in range(size) if j%n<n//2]
    for i in left:
        reflected=mirror(i)
        if any(not (matrix[i,j]-matrix[reflected,mirror(j)]).contains(0) for j in range(size)):
            raise ValueError('Matrix mirror differs')
        if any(not (rhs[i,drive]-rhs[reflected,drive]).contains(0) for drive in range(4)):
            raise ValueError('RHS is not mirror-even')
        if any(not (loads[row,i]-loads[row,reflected]).contains(0) for row in range(4)):
            raise ValueError('Load row is not mirror-even')
    if (matrix[left[0],left[0]]-matrix[left[0],mirror(left[0])]).contains(0):
        raise ValueError('One-sided reflection mutation was admitted')
    even=acb_mat(len(left),len(left),[matrix[i,j]+matrix[i,mirror(j)] for i in left for j in left])
    drive=acb_mat(len(left),4,[rhs[i,d] for i in left for d in range(4)])
    observe=acb_mat(4,len(left),[loads[i,j]+loads[i,mirror(j)] for i in range(4) for j in left])
    actual=observe*even.solve(drive)
    direct=loads*matrix.solve(rhs)
    ell=infnorm(actual-direct)
    if any(not (a-b).contains(0) for a,b in zip(actual.entries(),direct.entries(),strict=True)):
        raise ValueError('Reduced interval load mismatch')
    return dict(reduced_rows=len(left), original_rows=size, observation_gap_inf_upper=upper(ell),
                one_sided_negative_control=True)


def pilot(repo):
    m,n=2,8
    physical,closed,segments,points=geometry(m,n)
    start=monotonic()
    matrix,integration_width=assemble(closed,segments,points)
    integrate_seconds=monotonic()-start
    rhs=inputs(points)
    load=load_map(physical,m,n)
    import horizontal_wake
    ref,frozen=horizontal_wake.load_inputs(repo)
    rosters, old_points, normals, old_rhs, panels=ref.received_context(0,m,n)
    ages=ref.age_partition(old_points,rosters)
    old=ref.ring_projection(old_points,normals,panels,0).astype(complex)
    old_delta=horizontal_wake.reduce_wake(ref)(old_points,normals,rosters,0,ref.subdivide(ages,4),48)
    old[:,8:16]+=old_delta[:,:8]
    old[:,24:32]+=old_delta[:,8:]
    gamma=np.linalg.solve(old,old_rhs)
    inv=np.linalg.inv(old)
    reference=np.stack([ref.loads(w,gamma[i*m*n:(i+1)*m*n])[[2,4],:]
                        for i,w in enumerate(rosters)]).reshape(4,4)
    path=repo/'tests/aero/fixtures/vmulti-harmonic-ideal-v1.json'
    record=next(r for r in frozen['records'] if r['case']==[0,m,n])
    raw=np.array(record['loads']).reshape(4,4,2)
    archive=raw[:,:,0]+1j*raw[:,:,1]
    eta,residual,phase=certify(matrix,rhs,load,ball_matrix(inv),ball_matrix(gamma),ball_matrix(archive))
    phase_max=max(max(x) for x in phase)
    separated=separated_bound(eta,matrix,rhs,load,ball_matrix(inv),ball_matrix(gamma),
                              ball_matrix(archive),ball_matrix(old),ball_matrix(old_rhs))
    independently_solved=load*matrix.solve(rhs)
    direct_phase=max(radius_angular(abs(z-y).upper(),y)
                     for z,y in zip(independently_solved.entries(),ball_matrix(archive).entries(),strict=True))
    if not (phase_max<PHASE and separated<PHASE and direct_phase<PHASE):
        raise ValueError('Phase budget not certified for pilot')
    rotated=archive.copy()
    rotated[3,1]*=np.exp(1j*np.radians(.1))
    _,_,mutant=certify(matrix,rhs,load,ball_matrix(inv),ball_matrix(gamma),ball_matrix(rotated))
    if not mutant[3][1]>PHASE:
        raise ValueError('Rotated-load negative control was admitted')
    failed=False
    try:
        age_coefficient(points[-1],segments[-1][1],segments[-1][2],eval_limit=2)
    except ValueError:
        failed=True
    if not failed:
        raise ValueError('Truncated integration was admitted')
    inverse_failed=False
    try:
        certify(matrix,rhs,load,acb_mat(32,32),ball_matrix(gamma),ball_matrix(archive))
    except ValueError:
        inverse_failed=True
    if not inverse_failed:
        raise ValueError('Defective inverse was accepted')
    return dict(case=[0,m,n], original_rows=len(points),integrals=len(points)*len(segments),
                integrated_seconds=integrate_seconds,
                archive_sha256=sha256(path.read_bytes()).hexdigest(),
                wake_max_integration_ball_radius=upper(integration_width),
                operator_gap_to_saved_quadrature_inf=upper(infnorm(matrix-ball_matrix(old))),
                verified_inverse_defect_inf=upper(eta), continuous_residual_inf=upper(residual),
                phase_upper_deg=[[upper(v) for v in row] for row in phase],
                max_phase_upper_deg=upper(phase_max),
                separated_phase_upper_deg=upper(separated),
                direct_ball_lu_phase_upper_deg=upper(direct_phase),
                quad48_load_reproduction_abs=float(np.max(np.abs(reference-archive))),
                rotated_load_phase_upper_deg=upper(mutant[3][1]),
                unresolved_integral_rejected=failed, defective_inverse_rejected=inverse_failed,
                mirror_reduction=check_reflection(matrix,rhs,load,m,n))


def one_probe(m,n,saved_path=None,centers=None):
    _,closed,segments,points=geometry(m,n)
    saved = np.load(saved_path,mmap_mode='r',allow_pickle=False) if saved_path else None
    if saved is not None and saved.shape != (len(points),len(points)):
        raise ValueError('Wrong saved matrix grid')
    tail_query = points[2*m*n-1]
    nearest_main_strip = min(range(n),key=lambda i: float(abs((segments[i][1][1]+segments[i][2][1])/2-tail_query[1])))
    out=[]
    for qi,si in ((m*n-1,n-1),(2*m*n-1,2*n-1),(2*m*n-1,nearest_main_strip)):
        q=points[qi]
        col,a,b=segments[si]
        age=age_coefficient(q,a,b)
        total=sum(project(q,x,y) for x,y in edges(closed[col]))+age
        result = dict(row=qi,column=col,wake=str(age),coefficient=str(total))
        selected = (centers or {}).get((m,qi,col))
        if saved is not None:
            entry=saved[qi,col]
            selected=[float(entry.real).hex(),float(entry.imag).hex()]
        if selected is not None:
            nominal=acb(*(arb(float.fromhex(v)) for v in selected))
            result['saved_q48_binary64_hex']=selected
            result['distance_to_saved_q48_upper']=upper(abs(total-nominal))
        out.append(result)
    return dict(case=[0,m,n], samples=out)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('repo',type=Path)
    parser.add_argument('mode',choices=('pilot','probe'))
    parser.add_argument('--saved-m32',type=Path)
    parser.add_argument('--saved-m64',type=Path)
    parser.add_argument('--centers',type=Path)
    args=parser.parse_args()
    centers={}
    if args.centers is not None:
        for item in json.loads(args.centers.read_bytes()):
            centers[item['m'],item['row'],item['column']]=item['binary64_hex']
    result=pilot(args.repo) if args.mode=='pilot' else [
        one_probe(m,128,path,centers)
        for m,path in zip((16,32,64),(None,args.saved_m32,args.saved_m64),strict=True)
    ]
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
