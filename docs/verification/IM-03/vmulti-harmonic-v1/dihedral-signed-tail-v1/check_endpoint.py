"""Compare the signed endpoint pair with independent finite closed rings."""
import argparse
import json
from pathlib import Path

from flint import arb

import certify_dihedral as geometry
import certify_phase as phase
import dihedral_small as three
import signed_tail as endpoint
import tail_control
import tail_dihedral


def main(repo):
    output=[]
    for n in (64,128):
        m=16
        _,q,norm,topo,*_=geometry.geometry(repo,m,n)
        _,frozen,_,_=phase.geometry(m,n)
        checks=((0,0),(m*n-1,n-1),(m*n,n),(2*m*n-n,n),(2*m*n-1,2*n-1))
        missed=0
        for eps in (arb(0),arb("1e-5")):
            endpoint.EPS=eps
            for row,source in checks:
                j,a,b=topo.release[source]
                face=tuple(three.shifted(v,j<m*n) for v in frozen[j])
                low,high=arb(128),arb(256)
                width=tail_dihedral.distance(a,b).upper()
                one=endpoint.factor(low)*endpoint.one_term(q[row],norm[row],a,b,low)
                two=endpoint.factor(high)*endpoint.one_term(q[row],norm[row],a,b,high)
                w1=endpoint.remainder(q[row],a,b,low,width)
                w2=endpoint.remainder(q[row],a,b,high,width)
                target=tail_control.closed(q[row],norm[row],face,a,b,eps,256)-tail_control.closed(
                    q[row],norm[row],face,a,b,eps,128)
                lead=one-two
                limit=(w1+w2).upper()
                omission=abs(target-lead).lower()
                reversal=abs(target+lead).lower()
                def independent(terminal):
                    return endpoint.factor(terminal)*(
                        tail_control.longitudinal(q[row],norm[row],b,terminal,eps,False)
                        -tail_control.longitudinal(q[row],norm[row],a,terminal,eps,False)
                        -tail_control.transverse_derivative(q[row],norm[row],a,b,terminal,eps,False))
                independently_signed=independent(low)-independent(high)
                correct=abs(target-lead).upper()
                if (not correct<limit or not reversal>correct
                        or not (independently_signed-lead).contains(0)
                        or (independently_signed+lead).contains(0)):
                    raise ValueError(f"Endpoint coefficient, sign negative, or radius failed: {n}/{row}/{j}")
                missed+=int(omission>0)
                output.append(dict(case=[5,m,n],row=row,column=j,core_m=str(eps),
                                   original_finite_delta=str(target),signed_endpoint_delta=str(lead),
                                   residual_upper=str(abs(target-lead).upper()),
                                   analytic_cutoff_allowance=str(limit),
                                   reversed_sign_gap_lower=str(reversal),omit_remainder_gap_lower=str(omission)))
        if missed!=len(checks)*2:
            raise ValueError("Dropping the remainder must fail on all independent controls")
    print(json.dumps(output,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
