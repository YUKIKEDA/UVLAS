"""Arb core-squared perturbation of selected exact ideal/positive wake coefficients."""
import argparse
import json
from pathlib import Path
from time import monotonic

from flint import acb,arb

import certify_phase as phase

CORE=arb("1e-5")
TOL=arb("1e-20")


def projection(q,a,b,core,analytic=False):
    r,s=phase.sub(q,a),phase.sub(q,b)
    square=core**2
    rr=acb(phase.dot(r,r)+square).sqrt(analytic=analytic)
    ss=acb(phase.dot(s,s)+square).sqrt(analytic=analytic)
    z=r[0]*s[1]-r[1]*s[0]
    return z*(rr+ss)/(4*phase.PI*rr*ss*(rr*ss+phase.dot(r,s)+square))


def compare(q,a,b,core):
    a0,b0=phase.shift_x(a,phase.LENGTH),phase.shift_x(b,phase.LENGTH)
    terminal=projection(q,b0,a0,core)-projection(q,b0,a0,arb(0))
    weight=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    def f(age,analytic):
        x,y=phase.shift_x(a,phase.U*age),phase.shift_x(b,phase.U*age)
        effect=sum(projection(q,v,w,core,analytic)-projection(q,v,w,arb(0),analytic)
                   for v,w in ((x,y),(y,b0),(a0,x)))
        return -phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*age).exp()*effect
    difference=acb.integral(f,0,phase.TERMINAL,abs_tol=TOL,rel_tol=TOL,
                            eval_limit=60_000,depth_limit=45)
    if not difference.is_finite():
        raise ValueError("Core perturbation could not be enclosed")
    return difference+weight*terminal


def main():
    tests=[]
    start=monotonic()
    for m in (16,32,64):
        _,static,release,q=phase.geometry(m,128)
        for near in (True,False):
            row=(2*m-1)*128
            col,a,b=release[128 if near else 0]
            s=sum(projection(q[row],v,w,CORE)-projection(q[row],v,w,arb(0))
                  for v,w in phase.edges(static[col]))
            delta=compare(q[row],a,b,CORE)
            whole=abs(s+delta)
            if not whole.is_finite():
                raise ValueError("M64 coefficient error not enclosed")
            tests.append(dict(m=m,n=128,row=row,column=col,relation="same-wing" if near else "cross-wing",
                              static_absolute_upper=str(abs(s).upper()),
                              dynamic_absolute_upper=str(abs(delta).upper()),
                              whole_absolute_lower=str(whole.lower()),
                              whole_absolute_upper=str(whole.upper())))
    if not arb(tests[-2]["whole_absolute_lower"]).lower()>arb("1e-6"):
        raise ValueError("Near-core norm witness did not distinguish the age-only allowance")
    print(json.dumps(dict(core_m="1e-5",tests=tests,elapsed_seconds=monotonic()-start),indent=2))


if __name__=="__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    main()
