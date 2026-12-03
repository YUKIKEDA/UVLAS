"""Check the same-grid tail against independent finite closed rings."""
import argparse
import json
from pathlib import Path

from flint import acb, arb

import certify_dihedral as geometry
import certify_phase as phase
import dihedral_small as three
from tail_dihedral import tail_rows


def cross(x,y):
    return (x[1]*y[2]-x[2]*y[1],x[2]*y[0]-x[0]*y[2],x[0]*y[1]-x[1]*y[0])


def transverse_derivative(q,n,a,b,s,e,analytic):
    a,b=phase.shift_x(a,s),phase.shift_x(b,s)
    x,y=phase.sub(q,a),phase.sub(q,b)
    dx=(arb(-1),arb(0),arb(0))
    epsilon=e**2
    r=acb(phase.dot(x,x)+epsilon).sqrt(analytic=analytic)
    t=acb(phase.dot(y,y)+epsilon).sqrt(analytic=analytic)
    dr,dt=-x[0]/r,-y[0]/t
    ab=r*t
    dab=dr*t+r*dt
    den=ab+phase.dot(x,y)+epsilon
    dden=dab-x[0]-y[0]
    den_full=ab*den
    derivative_den=dab*den+ab*dden
    c=phase.dot(cross(x,y),n)
    dc=phase.dot(cross(dx,y),n)+phase.dot(cross(x,dx),n)
    numerator=c*(r+t)
    derivative_num=dc*(r+t)+c*(dr+dt)
    return (derivative_num-numerator*derivative_den/den_full)/(4*phase.PI*den_full)


def longitudinal(q,n,p,s,epsilon,analytic):
    d=phase.sub(q,phase.shift_x(p,s))
    r=acb(phase.dot(d,d)+epsilon**2).sqrt(analytic=analytic)
    return (n[2]*d[1]-n[1]*d[2])/(4*phase.PI*r**3)


def connected(q,n,a,b,eps,flip=False):
    def integrand(s,analytic):
        p=longitudinal(q,n,b,s,eps,analytic)-longitudinal(q,n,a,s,eps,analytic)
        cc=transverse_derivative(q,n,a,b,s,eps,analytic)
        return (-phase.J*phase.OMEGA/phase.U*s).exp()*(p+cc if flip else p-cc)
    return acb.integral(integrand,128,256,abs_tol=arb("1e-18"),rel_tol=arb("1e-18"),
                        eval_limit=10_000,depth_limit=30)


def closed(q,n,face,a,b,e,length):
    old,age=phase.LENGTH,phase.TERMINAL
    try:
        phase.LENGTH=arb(length)
        phase.TERMINAL=phase.LENGTH/phase.U
        p=(face[0],face[1],phase.shift_x(b,phase.LENGTH),phase.shift_x(a,phase.LENGTH))
        static=sum(three.projection(q,n,u,v,e) for u,v in phase.edges(p))
        return static+three.age_column(q,n,a,b,e)
    finally:
        phase.LENGTH,phase.TERMINAL=old,age


def main(repo):
    m,n=16,64
    _,q,norm,topo,*_=geometry.geometry(repo,m,n)
    _,stored,_,_=phase.geometry(m,n)
    pairs=((0,0),(1023,63),(1024,64),(1984,64),(1370,111))
    result=[]
    for epsilon in (arb(0),arb("1e-5")):
        for row,source in pairs:
            j,a,b=topo.release[source]
            p=tuple(three.shifted(v,j<m*n) for v in stored[j])
            finite=closed(q[row],norm[row],p,a,b,epsilon,256)-closed(q[row],norm[row],p,a,b,epsilon,128)
            proof=connected(q[row],norm[row],a,b,epsilon)
            mutant=connected(q[row],norm[row],a,b,epsilon,True)
            limit=tail_rows([q[row]],[(j,a,b)])[0][0]
            if (not (finite-proof).contains(0) or not abs(finite).upper()<limit
                    or (mutant-finite).contains(0)):
                raise ValueError(f"Tail comparison, cutoff allowance, or sign control failed at {(row,j)}")
            result.append(dict(row=row,original_release_column=j,core_m=str(epsilon),
                               finite_delta=str(finite),derivative_delta=str(proof),
                               wrong_transverse_sign_gap_lower=str(abs(mutant-finite).lower()),
                               coefficient_cutoff_bound=str(limit)))
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
