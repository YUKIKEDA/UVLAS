"""Pair wake edges in 3D, then project each segment onto the receiver normal."""
import argparse
import importlib.util
import hashlib
import json
from pathlib import Path

import numpy as np

DRIVER_SHA = '7985e69fc20b9d9a6decd7dc07b7a53d7ce9a16b1f6602fb1dba38b18b286f17'
GRIDS = ((2, 8), (4, 16), (8, 32), (16, 32), (8, 64))


def load_driver(repo):
    driver = repo / 'docs/verification/IM-03/vmulti-harmonic-v1/grid-axes-v1/refine_grid.py'
    if hashlib.sha256(driver.read_bytes()).hexdigest() != DRIVER_SHA:
        raise ValueError('Independent grid driver digest differs')
    spec = importlib.util.spec_from_file_location('grid_driver', driver)
    if spec is None or spec.loader is None:
        raise RuntimeError('Cannot load the independent grid driver')
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


def projection(head, tail, separation_squared, factor, length):
    first = np.sqrt(head**2 + separation_squared)
    last = np.sqrt(tail**2 + separation_squared)
    same = head * tail > 0
    other = ~same
    length = np.broadcast_to(length, head.shape)
    separation_squared = np.broadcast_to(separation_squared, head.shape)
    integral = np.empty_like(head)
    integral[other] = (head[other] / first[other] - tail[other] / last[other]) / separation_squared[other]
    h, t, a, b = head[same], tail[same], first[same], last[same]
    integral[same] = length[same] * (h+t) / (a*b*(h*b+t*a))
    return factor * integral / (4*np.pi)


def reduced_wake(ref, *, reverse_terminal=False):
    def action(points, normals, wings, core, boundaries, order):
        if not np.array_equal(ref.FLOW[1:], [0,0]):
            raise ValueError('This pairing uses streamwise transport along positive x')
        whole = [w[-1] for w in wings]
        left = np.concatenate([w[:-1] for w in whole])
        right = np.concatenate([w[1:] for w in whole])
        te = np.concatenate(whole)
        boundary = len(whole[0])
        starts = np.r_[np.arange(boundary-1), boundary+np.arange(len(whole[1])-1)]
        ends = starts+1
        edges = right-left
        edge_length = np.linalg.norm(edges, axis=1)
        ex, ey, ez = (edges/edge_length[:,None]).T
        px, py, pz = points.T[:, :, None, None]
        nx, ny, nz = normals.T[:, :, None, None]
        lx,ly,lz = (left.T)
        tx,ty,tz = (te.T)
        dx,dy,dz = px-lx,py-ly,pz-lz
        dx_te,dy_te,dz_te = px-tx,py-ty,pz-tz
        core_squared = core**2
        cx = ey*dz - ez*dy
        def transverse(shift):
            x = dx-shift
            h = ex*x + ey*dy + ez*dz
            cy = ez*x - ex*dz
            cz = ex*dy - ey*x
            return projection(h, h-edge_length, cx**2+cy**2+cz**2+core_squared,
                              nx*cx+ny*cy+nz*cz, edge_length)

        terminal = transverse(ref.LENGTH)[:,0,:]
        nodes, weights = np.polynomial.legendre.leggauss(order)
        halves = np.diff(boundaries)/2
        ages = (boundaries[:-1,None]+halves[:,None]*(1+nodes)).ravel()
        weights = (halves[:,None]*weights).ravel()*(-1j*ref.OMEGA)*np.exp(-1j*ref.OMEGA*ages)
        result = (1 if reverse_terminal else -1)*terminal*np.sum(weights)
        for i in range(0,len(ages),14):
            batch = ages[None,i:i+14,None]*ref.FLOW[0]
            head = dx_te-batch
            tail = np.broadcast_to(dx_te-ref.LENGTH,head.shape)
            stream = projection(head,tail,dy_te**2+dz_te**2+core_squared,
                                -ny*dz_te+nz*dy_te,ref.LENGTH-batch)
            net = transverse(batch)+stream[:,:,ends]-stream[:,:,starts]
            result += np.einsum('qae,a->qe',net,weights[i:i+batch.shape[1]])
        return result
    return action


def check_rows(ref, direct, paired, rules, angle, m, n, cap):
    rosters, points, normals, _, _ = ref.received_context(angle,m,n)
    age = ref.age_partition(points,rosters)
    count = len(points)
    selection=np.unique([0,n-1,count//2-1,count//2,count-n-1,count-1])
    selected, normal = points[selection], normals[selection]
    checks=[]
    for order,pieces in rules:
        partition=ref.subdivide(age,pieces)
        expected=direct(selected,normal,rosters,0,partition,order)
        actual=paired(selected,normal,rosters,0,partition,order)
        mutant=reduced_wake(ref,reverse_terminal=True)(selected,normal,rosters,0,partition,order)
        scale=np.linalg.norm(expected,axis=1)
        if np.any(scale <= 0):
            raise ValueError('Cannot compare a zero direct row')
        relative=float(np.max(np.linalg.norm(actual-expected,axis=1)/scale))
        invalid=float(np.min(np.linalg.norm(mutant-expected,axis=1)/scale))
        if not relative < cap or not invalid > cap:
            raise RuntimeError(f'Direct row comparison or terminal orientation failed: {relative} {invalid}')
        checks.append(dict(gauss_order=order,direct_row_relative=relative,
                           reversed_terminal_min_row_relative=invalid,
                           receiver_indices=selection.tolist()))
    return checks


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--sample-only',action='store_true')
    parser.add_argument('angle',type=int,choices=(0,5))
    parser.add_argument('m',type=int)
    parser.add_argument('n',type=int)
    args=parser.parse_args()
    if (args.m,args.n) not in GRIDS:
        parser.error('Unplanned grid')
    if args.output.exists():
        raise FileExistsError(args.output)
    runner=load_driver(args.root)
    ref,frozen=runner.load_inputs(args.root)
    direct=ref.additive_wake
    paired=reduced_wake(ref)
    rows=check_rows(ref,direct,paired,runner.RULES,args.angle,args.m,args.n,runner.CAP)
    print(json.dumps(dict(case=[args.angle,args.m,args.n],direct_sample=rows)),flush=True)
    if args.sample_only:
        result=dict(case=[args.angle,args.m,args.n],direct_sample=rows)
    else:
        ref.additive_wake=paired
        result=runner.solve_grid(ref,frozen,args.angle,args.m,args.n)
        result['dihedral_reduction_direct_sample']=rows
    with args.output.open('x',encoding='utf-8',newline='\n') as output:
        json.dump(result,output,indent=2,allow_nan=False)
        output.write('\n')


if __name__=='__main__':
    main()
