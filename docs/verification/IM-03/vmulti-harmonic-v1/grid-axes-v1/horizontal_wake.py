"""Horizontal reduction of the same finite closed-ring wake integral."""
import argparse
import json
from pathlib import Path
import numpy as np
from refine_grid import CAP, RULES, load_inputs, solve_grid


def projection(head, tail, perpendicular, dz, length):
    """Signed normal projection of one ideal segment with horizontal endpoints."""
    radius_squared = perpendicular**2 + dz**2
    first = np.sqrt(head**2 + radius_squared)
    last = np.sqrt(tail**2 + radius_squared)
    forward = head * tail > 0
    backward = ~forward
    denominator_length = np.broadcast_to(length, head.shape)
    projected = np.empty_like(head)
    projected[backward] = (
        (head[backward]/first[backward] - tail[backward]/last[backward])
        / radius_squared[backward]
    )
    h,t,a,b = head[forward],tail[forward],first[forward],last[forward]
    projected[forward] = denominator_length[forward] * (h+t) / (a*b*(h*b+t*a))
    return perpendicular*projected/(4*np.pi)


def reduce_wake(ref):
    """Pair streamwise edge occurrences and factor the constant terminal edge."""
    def update(points, normals, wings, core, boundaries, order):
        if core != 0 or not np.all(normals == (0,0,1)):
            raise ValueError('The scalar reduction needs ideal normal velocity on horizontal wings')
        whole = [wing[-1] for wing in wings]
        left = np.concatenate([row[:-1] for row in whole]); right = np.concatenate([row[1:] for row in whole])
        te = np.concatenate(whole)
        starts = np.concatenate((np.arange(len(whole[0])-1), len(whole[0])+np.arange(len(whole[1])-1)))
        finishes = starts+1
        if np.any(left[:,2] != right[:,2]):
            raise ValueError('The scalar reduction needs horizontal trailing strips')
        px,py,pz = points.T[:, :, None, None]
        wedge = right-left
        span = np.sqrt(wedge[:,0]**2 + wedge[:,1]**2)
        ex,ey=wedge[:,0]/span,wedge[:,1]/span
        dx,dy,dz = px-left[:,0],py-left[:,1],pz-left[:,2]
        dx_te,dy_te,dz_te = px-te[:,0],py-te[:,1],pz-te[:,2]
        nodes, weights = np.polynomial.legendre.leggauss(order)
        halves = np.diff(boundaries)/2
        ages = (boundaries[:-1,None] + halves[:,None]*(nodes+1)).ravel()
        weight = (halves[:,None]*weights).ravel()*(-1j*ref.OMEGA)*np.exp(-1j*ref.OMEGA*ages)
        # The terminal cross-strip segment is opposite to the release orientation.
        x_terminal = dx-ref.LENGTH
        along = x_terminal*ex + dy*ey
        perpendicular = dy*ex-x_terminal*ey
        terminal = projection(along, along-span, perpendicular, np.broadcast_to(dz,along.shape), span)
        value = -terminal[:,0,:]*np.sum(weight)
        for j in range(0,len(ages),14):
            shift = ages[None,j:j+14,None]*ref.FLOW[0]
            x = dx-shift
            along=x*ex + dy*ey
            perpendicular=dy*ex-x*ey
            previous=projection(along,along-span,perpendicular,np.broadcast_to(dz,along.shape), span)
            head=dx_te-shift
            tail=np.broadcast_to(dx_te-ref.LENGTH,head.shape)
            long=projection(head,tail,np.broadcast_to(dy_te,head.shape),
                            np.broadcast_to(dz_te,head.shape),ref.LENGTH-shift)
            rings=previous + (long[:,:,finishes]-long[:,:,starts])
            value += np.einsum('qae,a->qe', rings, weight[j:j+shift.shape[1]])
        return value
    return update


def verify_sample(ref, m, n):
    vertices, points, normal, _, _ = ref.received_context(0,m,n)
    bounds = ref.age_partition(points,vertices)
    count=len(points)
    selection=np.unique([0,n-1,count//2-1,count//2,count-n-1,count-1])
    rows=[]
    reduced=reduce_wake(ref)
    for order,pieces in RULES:
        partitions=ref.subdivide(bounds,pieces)
        plain=ref.additive_wake(points[selection],normal[selection],vertices,0,partitions,order)
        fast=reduced(points[selection],normal[selection],vertices,0,partitions,order)
        row=float(max(np.linalg.norm(fast-plain,axis=1)/np.linalg.norm(plain,axis=1)))
        maximum=float(np.max(np.abs(plain-fast)))
        if row >= CAP:
            raise ValueError(f'Two independent wake forms differ at {(m,n)}')
        rows.append(dict(gauss_order=order,direct_row_relative=row,absolute=maximum,
                         receiver_indices=selection.tolist()))
    return rows


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--sample-only',action='store_true')
    parser.add_argument('m',type=int); parser.add_argument('n',type=int)
    args=parser.parse_args()
    if args.output.exists(): raise FileExistsError(args.output)
    ref,frozen = load_inputs(args.root)
    sample = verify_sample(ref,args.m,args.n)
    if args.sample_only:
        result=dict(case=[0,args.m,args.n],direct_sample=sample)
    else:
        ref.additive_wake = reduce_wake(ref)
        result=solve_grid(ref,frozen,0,args.m,args.n)
        result['horizontal_reduction_direct_sample']=sample
    with args.output.open('x',encoding='utf-8') as out:
        json.dump(result,out,indent=2,allow_nan=False)
        out.write('\n')


if __name__=='__main__':
    main()
