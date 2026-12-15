"""Independently check both receiver sides for the M64 signed tail."""
import argparse
import json
from pathlib import Path

from flint import arb

import certify_dihedral as geometry
import certify_phase as phase
import dihedral_small as three
import high_endpoint as high
import tail_control
import tail_dihedral as broad


def main(repo):
    m,n=64,128
    _,q,normal,topo,*other=geometry.geometry(repo,m,n)
    mirror=other[-1]
    _,closed,_,_=phase.geometry(m,n)
    shapes=((0,0),(8076,n-1),(8192,n+19),(16261,2*n-1))
    output=[]
    paired=0
    for row,selected in shapes:
        _,a,b=topo.release[selected]
        # Reversal restores the ordering of the reflected TE edge.
        other_col=selected//n*n+n-1-selected%n
        _,aa,bb=topo.release[other_col]
        h=high.leading(q[row],normal[row],a,b,arb(128),arb(0))
        hh=high.leading(q[mirror[row]],normal[mirror[row]],aa,bb,arb(128),arb(0))
        if not (h-hh).contains(0):
            raise ValueError("Signed endpoint must follow the original source reflection")
        paired+=1
        for i,k in ((row,selected),(int(mirror[row]),other_col)):
            j,u,v=topo.release[k]
            face=tuple(three.shifted(p,j<m*n) for p in closed[j])
            old=tail_control.closed(q[i],normal[i],face,u,v,arb(0),128)
            new=tail_control.closed(q[i],normal[i],face,u,v,arb(0),256)
            leading=high.leading(q[i],normal[i],u,v,arb(128),arb(0))-high.leading(
                q[i],normal[i],u,v,arb(256),arb(0))
            width=broad.distance(u,v).upper()
            radius=(high.analytic_remainder(q[i],u,v,arb(128),width)+
                    high.analytic_remainder(q[i],u,v,arb(256),width)).upper()
            error=abs(new-old-leading).upper()
            if not error<radius or not abs(new-old+leading).lower()>radius:
                raise ValueError("Independent M64 closed tail or reversed term failed")
            output.append(dict(original_row=i,source_col=j,independent_closed_128_to_256=str(new-old),
                               signed_endpoint_difference=str(leading),observed_residual_upper=str(error),
                               analytic_remainder_upper=str(radius)))
    print(json.dumps(dict(case=[5,m,n],exact_reflection_pairs=paired,direct_original_coefficients=output),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    main(p.parse_args().repo)
