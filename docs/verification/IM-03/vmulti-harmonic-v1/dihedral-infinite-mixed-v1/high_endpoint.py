"""Higher certified endpoint terms on existing ideal-kernel archives."""
import argparse
from contextlib import redirect_stdout
from fractions import Fraction
from io import StringIO
import json
from math import factorial, prod
from pathlib import Path

from flint import acb, arb, arb_series

import certify_phase as phase
import positive_observations as observe
import signed_tail as retained

ORDER=5
J=phase.J
K=retained.K
UNIT=retained.UNIT
LENGTH=retained.L
WEIGHTS=tuple((-J*K*LENGTH).exp()*factorial(i)/(J*K)**(i+1)
              for i in range(ORDER-1))


def inverse_power_constant(order):
    # The inner quadratic differentiates only into one or two directions.
    # Counts correspond to all partitions into singletons and pairs.
    return sum(factorial(order)//(2**m*factorial(m)*factorial(order-2*m)) *
               prod(range(3,2*(order-m)+2,2)) for m in range(order//2+1))


def velocity_derivative_constant(order):
    return inverse_power_constant(order)+order*inverse_power_constant(order-1)


def remainder_constant(order):
    return 2*(Fraction(velocity_derivative_constant(order))+
              Fraction(velocity_derivative_constant(order+1),order+2))


def analytic_remainder(q,a,b,length,width):
    d=(length+min(a[0].lower(),b[0].lower())-q[0]).lower()
    if not d>0 or not K>0:
        raise ValueError("Higher signed tail needs a downstream cutoff and positive frequency")
    constant=remainder_constant(ORDER)
    return (arb(constant.numerator)*width/(constant.denominator*UNIT*K**ORDER*d**(ORDER+2))).upper()


def h_taylor(q,n,a,b,length,eps):
    edge=phase.sub(b,a)
    x=phase.sub(q,phase.shift_x(a,length))
    y=phase.sub(q,phase.shift_x(b,length))
    eps2=eps**2
    rsq=arb_series([phase.dot(x,x)+eps2,-2*x[0],arb(1)],prec=ORDER)
    tsq=arb_series([phase.dot(y,y)+eps2,-2*y[0],arb(1)],prec=ORDER)
    xy=arb_series([phase.dot(x,y)+eps2,-x[0]-y[0],arb(1)],prec=ORDER)
    r,t=rsq.sqrt(),tsq.sqrt()
    p=r*t
    c=phase.dot(retained.cross(edge,x),n)
    dc=n[2]*edge[1]-n[1]*edge[2]
    numerator=arb_series([c,dc],prec=ORDER)
    transverse=numerator*(r+t)/(p*(p+xy))
    longitudinal=(n[2]*y[1]-n[1]*y[2])/(tsq*t)-(n[2]*x[1]-n[1]*x[2])/(rsq*r)
    return (longitudinal-transverse.derivative())/UNIT


def leading(q,n,a,b,length,eps):
    expansion=h_taylor(q,n,a,b,length,eps)
    if length==LENGTH:
        powers=WEIGHTS
    else:
        powers=tuple((-J*K*length).exp()*factorial(i)/(J*K)**(i+1) for i in range(ORDER-1))
    return sum(expansion[j]*v for j,v in enumerate(powers))


def row_receipt(i):
    points,normals,edges,g,weights=retained.STATE
    q,n=points[i],normals[i]
    action=[acb(0) for _ in range(4)]
    residual=[arb(0) for _ in range(4)]
    total=arb(0)
    sum_remaining=arb(0)
    for col,(a,b,length) in enumerate(edges):
        h=leading(q,n,a,b,LENGTH,arb(0))
        remain=analytic_remainder(q,a,b,LENGTH,length)
        total+=(abs(h)+remain).upper()
        sum_remaining+=remain
        for j in range(4):
            action[j]+=h*g[j][col]
            residual[j]+=remain*weights[j][col]
    return i,[observe.rz(h) for h in action],[str(e.upper()) for e in residual],str(total.upper()),str(sum_remaining.upper())


def main(repo,root,m,n):
    if (m,n) not in ((8,32),(8,64),(16,32),(16,64),(16,128),(32,64),(32,128)):
        raise ValueError("Unknown 5-degree mixed-grid owner")
    # Reuse exact archive ownership, archived candidate hashes and the entire
    # residual propagation. Change only the physical per-entry tail proof.
    retained.row_receipt=row_receipt
    out=StringIO()
    with redirect_stdout(out):
        retained.main(repo,root,(5,m,n),4)
    result=json.loads(out.getvalue())
    result["endpoint_terms"]=ORDER-1
    result["integration_order"]=ORDER
    result["operator_tail_remainder_row_l1_upper"]=result.pop("twice_integrated_row_l1_upper")
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("root",type=Path)
    p.add_argument("m",type=int)
    p.add_argument("n",type=int)
    a=p.parse_args()
    main(a.repo,a.root,a.m,a.n)
