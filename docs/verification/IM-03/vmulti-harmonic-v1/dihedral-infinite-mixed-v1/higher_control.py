"""Check the higher endpoint expansion against independent finite closures."""
import argparse
import json
from pathlib import Path

from flint import arb

import certify_dihedral as geometry
import certify_phase as phase
import dihedral_small as three
import high_endpoint as high
import signed_tail as first
import tail_control
import tail_dihedral


def main(repo):
    rows=[]
    for m,n in ((8,32),(16,64),(32,128)):
        _,q,normal,topology,*_=geometry.geometry(repo,m,n)
        _,closed,_,_=phase.geometry(m,n)
        shapes=((0,0),(m*n-1,n-1),(m*n,n+8),(2*m*n-n,2*n-1))
        for i,edge in shapes:
            col,a,b=topology.release[edge]
            q0,n0=q[i],normal[i]
            face=tuple(three.shifted(v,col<m*n) for v in closed[col])
            width=tail_dihedral.distance(a,b).upper()
            finite=tail_control.closed(q0,n0,face,a,b,arb(0),256)-tail_control.closed(
                q0,n0,face,a,b,arb(0),128)
            approximated=[]
            only_first=[]
            radii=[]
            for length in (arb(128),arb(256)):
                words=high.h_taylor(q0,n0,a,b,length,arb(0))
                independent=first.one_term(q0,n0,a,b,length)
                if not (words[0]-independent).contains(0):
                    raise ValueError("First entry of the Taylor expansion changed")
                only_first.append(first.factor(length)*independent)
                approximated.append(high.leading(q0,n0,a,b,length,arb(0)))
                radii.append(high.analytic_remainder(q0,a,b,length,width))
            expected=approximated[0]-approximated[1]
            allowance=sum(radii).upper()
            err=abs(finite-expected)
            error_reversed=abs(finite+expected)
            error_omit_higher=abs(finite-(only_first[0]-only_first[1]))
            if not err.upper()<allowance or not error_reversed.lower()>allowance or not err.lower()>0:
                raise ValueError("Higher expansion failed closed contour or sign/remainder control")
            rows.append(dict(case=[5,m,n],row=i,release_column=col,finite=str(finite),endpoint=str(expected),
                             residual=str(err),remainder_upper=str(allowance),
                             reversed_sign_gap_lower=str(error_reversed.lower()),
                             omitted_higher_terms_gap_lower=str(error_omit_higher.lower()),
                             first_term_only_outside_higher_allowance=error_omit_higher.lower()>allowance))
    if sum(r["first_term_only_outside_higher_allowance"] for r in rows)<len(rows)//2:
        raise ValueError("Omitted higher terms were not discriminated")
    print(json.dumps(dict(controls=rows,integration_order=high.ORDER,
                          remainder_multiplier=str(high.remainder_constant(high.ORDER))),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
