"""Verify oriented edge reuse and matrix-free primal / dual actions."""
import argparse
from dataclasses import dataclass
import json
from time import monotonic

from flint import acb, acb_mat, arb

import certify_phase as phase


@dataclass
class Counters:
    closed: int = 0
    variable: int = 0
    integrals: int = 0
    terminal: int = 0


class Topology:
    def __init__(self, m, n, closed, release):
        self.n=n
        self.m=m
        self.faces=[]
        self.edges=[]
        self.edge_by_nodes={}
        self.release=release
        self.terminals=[]
        for face,coords in enumerate(closed):
            wing,cell=divmod(face,m*n)
            chord,span=divmod(cell,n)
            nodes=((wing,chord,span),(wing,chord,span+1),
                   (wing,chord+1,span+1),(wing,chord+1,span))
            incidence=[]
            for j,l in ((0,1),(1,2),(2,3),(3,0)):
                first,last=nodes[j],nodes[l]
                sign=1 if first<last else -1
                key=(first,last) if sign==1 else (last,first)
                if key not in self.edge_by_nodes:
                    self.edge_by_nodes[key]=len(self.edges)
                    self.edges.append((coords[j],coords[l]) if sign==1 else (coords[l],coords[j]))
                k=self.edge_by_nodes[key]
                matched=(coords[j],coords[l]) if sign==1 else (coords[l],coords[j])
                if not all(x.overlaps(y) for a,b in zip(self.edges[k],matched,strict=True)
                           for x,y in zip(a,b,strict=True)):
                    raise ValueError('A structural edge was reused with a different endpoint')
                incidence.append((k,sign))
            self.faces.append(tuple(incidence))
            if chord==m-1:
                self.terminals.append((face,*incidence[2]))
        if len(self.edges)!=2*((m+1)*n+m*(n+1)):
            raise ValueError('Structured edge count differs')

    def mirror(self, row):
        chord,span=divmod(row,self.n)
        return chord*self.n+self.n-1-span


def upper(x):
    return str(x.upper())


def check_overlap(x,y):
    if not (x-y).contains(0):
        raise ValueError(f'Independent enclosure mismatch: {x} versus {y}')
    return abs(x-y).upper()


def center_radius(z):
    return abs(z-acb(z.real.mid(),z.imag.mid())).upper()


def segment_integral(q,a,b,dynamic_a,dynamic_b,counts):
    def integrand(age, analytic):
        counts.variable+=1
        x=phase.shift_x(a,phase.U*age) if dynamic_a else a
        y=phase.shift_x(b,phase.U*age) if dynamic_b else b
        return -phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*age).exp()*phase.project(q,x,y,analytic)
    counts.integrals+=1
    result=acb.integral(integrand,0,phase.TERMINAL,abs_tol=phase.TOL,rel_tol=phase.TOL,
                        depth_limit=40,eval_limit=30_000)
    if not result.is_finite() or not center_radius(result)<arb('1e-13'):
        raise ValueError('Shared-edge age integral was not enclosed')
    return result


def direct_age(q,a,b,counts):
    terminal_a=phase.shift_x(a,phase.LENGTH)
    terminal_b=phase.shift_x(b,phase.LENGTH)
    terminal=phase.project(q,terminal_b,terminal_a)
    counts.terminal+=1
    def integrand(age, analytic):
        counts.variable+=3
        p=phase.shift_x(a,phase.U*age)
        r=phase.shift_x(b,phase.U*age)
        ring=(phase.project(q,p,r,analytic)+phase.project(q,r,terminal_b,analytic)
              +phase.project(q,terminal_a,p,analytic)+terminal)
        return -phase.J*phase.OMEGA*(-phase.J*phase.OMEGA*age).exp()*ring
    counts.integrals+=1
    result=acb.integral(integrand,0,phase.TERMINAL,abs_tol=phase.TOL,rel_tol=phase.TOL,
                         depth_limit=40,eval_limit=30_000)
    if not result.is_finite() or not center_radius(result)<arb('1e-13'):
        raise ValueError('Independent age integral was not enclosed')
    return result


def direct_row(q,closed,segments,counts):
    coefficients=[]
    for panel in closed:
        counts.closed+=4
        coefficients.append(sum(phase.project(q,a,b) for a,b in phase.edges(panel)))
    for face,a,b in segments:
        coefficients[face]+=direct_age(q,a,b,counts)
    return coefficients


def shared_row(topology,q,counts,selected=None):
    if selected is None:
        selected=range(len(topology.faces))
    selected=set(selected)
    used={k for face in selected for k,_ in topology.faces[face]}
    edges={}
    for i in sorted(used):
        edges[i]=phase.project(q,*topology.edges[i])
        counts.closed+=1
    age={}
    auxiliary={}
    weight=(-phase.J*phase.OMEGA*phase.TERMINAL).exp()-1
    for (face,a,b),(_,terminal,sign) in zip(topology.release,topology.terminals,strict=True):
        if face not in selected:
            continue
        wing,span=divmod(face,topology.n)
        left,right=(wing,span),(wing,span+1)
        for key,node in ((left,a),(right,b)):
            if key not in auxiliary:
                auxiliary[key]=segment_integral(q,node,phase.shift_x(node,phase.LENGTH),True,False,counts)
        birth=segment_integral(q,a,b,True,True,counts)
        age[face]=birth+auxiliary[right]-auxiliary[left]+weight*sign*edges[terminal]
    return edges,age,auxiliary


def coefficients(topology,edges,age,selected):
    out={}
    for j in selected:
        out[j]=sum(sign*edges[k] for k,sign in topology.faces[j])+age.get(j,0)
    return out


def primal_gather(topology,x):
    values=[acb(0) for _ in topology.edges]
    for j,incidence in enumerate(topology.faces):
        for k,sign in incidence:
            values[k]+=sign*x[j]
    return values


def reflected(values,topology):
    return [values[topology.mirror(i)] for i in range(len(values))]


class Direction:
    def __init__(self,topology,x,z):
        self.even=all(x[i].is_exact() and z[i].is_exact()
                      and x[i]==x[topology.mirror(i)] and z[i]==z[topology.mirror(i)]
                      for i in range(len(x)))
        self.inputs=(x,) if self.even else (x,reflected(x,topology))
        self.strengths=[primal_gather(topology,s) for s in self.inputs]
        self.load_weights=z
        self.primal=[acb(0) for _ in x]
        self.static_dual=[[acb(0) for _ in topology.edges] for _ in self.inputs]
        self.dual=[acb(0) for _ in x]
        self.direction_products=0

    def apply_row(self,topology,p,edges,age):
        mirror=topology.mirror(p)
        targets=(p,) if self.even else (p,mirror)
        for idx,j in enumerate(targets):
            xv=self.inputs[idx]
            self.primal[j]=(sum(g*self.strengths[idx][k] for k,g in edges.items())
                            +sum(v*xv[k] for k,v in age.items()))
            for k,value in edges.items():
                self.static_dual[idx][k]+=value*self.load_weights[j]
            for k,value in age.items():
                panel=k if idx==0 else topology.mirror(k)
                self.dual[panel]+=value*self.load_weights[j]
            self.direction_products+=2*(len(edges)+len(age))
        if self.even:
            self.primal[mirror]=self.primal[p]

    def finish(self,topology):
        for j,incidence in enumerate(topology.faces):
            k=topology.mirror(j)
            self.dual[j]+=sum(sign*self.static_dual[0][edge] for edge,sign in incidence)
            if not self.even:
                self.dual[j]+=sum(sign*self.static_dual[1][edge] for edge,sign in topology.faces[k])
        final=self.dual
        if self.even:
            final=[a+b for a,b in zip(final,reflected(final,topology),strict=True)]
        return self.primal,final


def explicit_even(topology,values):
    # Store the exact same chosen value on the two panels of each mirror orbit.
    centers=[acb(arb(float(v.real.mid())),arb(float(v.imag.mid()))) for v in values]
    return [centers[min(i,topology.mirror(i))] for i in range(len(centers))]


def count_sum(counters):
    return {key:sum(getattr(item,key) for item in counters)
            for key in ('closed','variable','integrals','terminal')}


def count_case(m,n):
    dim=2*m*n
    unique=2*((m+1)*n+m*(n+1))
    return dict(grid=[m,n],rows=dim,representative_rows=dim//2,
                original_closed_edge_evaluations=4*dim**2,
                shared_closed_edge_evaluations=unique*dim//2,
                static_unique_edges_per_receiver=unique,
                old_dynamic_segment_terms_per_receiver=6*n,
                shared_dynamic_segment_functions_per_receiver=2*(2*n+1),
                original_closed_ring_age_integral_calls=dim*2*n,
                mirrored_shared_edge_age_integral_calls=(dim//2)*2*(2*n+1))


def pilot():
    m,n=2,8
    physical,closed,segments,points=phase.geometry(m,n)
    topology=Topology(m,n,closed,segments)
    original_counts=[Counters() for _ in points]
    start=monotonic()
    direct=[direct_row(p,closed,segments,count) for p,count in zip(points,original_counts,strict=True)]
    direct_seconds=monotonic()-start
    shared= Counters()
    size=len(points)
    matrix=acb_mat(size,size,[z for line in direct for z in line])
    b=phase.inputs(points)
    l=phase.load_map(physical,m,n)
    g=matrix.solve(acb_mat(size,1,[b[i,1] for i in range(size)]))
    z=matrix.transpose().solve(acb_mat(size,1,[l[3,i] for i in range(size)]))
    # Include non-even inputs, so a reflection bug cannot be hidden by the physical vectors.
    artificial=[acb(i/32, ((7*i)%11-5)/16) for i in range(size)]
    pairs=((explicit_even(topology,g.entries()),explicit_even(topology,z.entries())),
           (artificial,artificial[::-1]))
    directions=[Direction(topology,x,d) for x,d in pairs]
    if not directions[0].even or directions[1].even:
        raise ValueError('Parity handling was not exercised')
    unresolved=acb(arb('1 +/- 0.1'))
    if Direction(topology,[unresolved]*size,[unresolved]*size).even:
        raise ValueError('Independent uncertain intervals were treated as equal exact values')
    max_coeff,max_width=arb(0),arb(0)
    representatives=[i for i in range(size) if i%n<n//2]
    start=monotonic()
    for i in representatives:
        edges,age,_=shared_row(topology,points[i],shared)
        if i==representatives[0]:
            first_edges,first_age=edges,age
        computed=coefficients(topology,edges,age,range(size))
        for j,value in computed.items():
            max_coeff=max(max_coeff,check_overlap(value,matrix[i,j]),
                          check_overlap(value,matrix[topology.mirror(i),topology.mirror(j)]))
            max_width=max(max_width,center_radius(value))
        for direction in directions:
            direction.apply_row(topology,i,edges,age)
    cases=[]
    for (x,d),direction in zip(pairs,directions,strict=True):
        expected_primal=matrix*acb_mat(size,1,x)
        expected_dual=matrix.transpose()*acb_mat(size,1,d)
        primal,dual=direction.finish(topology)
        primal_gap=max(check_overlap(a,b) for a,b in zip(primal,expected_primal.entries(),strict=True))
        dual_gap=max(check_overlap(a,b) for a,b in zip(dual,expected_dual.entries(),strict=True))
        if max(primal_gap,dual_gap)>arb('1e-9'):
            raise ValueError('Shared-edge enclosure too wide')
        cases.append(dict(even_copy=direction.even, direction_complex_products=direction.direction_products,
                          primal_gap_upper=upper(primal_gap),dual_gap_upper=upper(dual_gap)))
    shared_seconds=monotonic()-start
    j=0
    k,sign=topology.faces[j][1]
    owners=sum(any(e==k for e,_ in parts) for parts in topology.faces)
    if owners!=2:
        raise ValueError('Mutation did not pick a shared edge')
    correct=coefficients(topology,first_edges,first_age,[j])[j]
    wrong=correct-2*sign*first_edges[k]
    if (wrong-matrix[0,j]).contains(0):
        raise ValueError('Reversed shared-edge sign survived')
    strip,_,_=segments[0]
    edge,water,stream=shared_row(topology,points[0],Counters(),[strip])
    correct_wake=coefficients(topology,edge,water,[strip])[strip]
    broken_wake=correct_wake+stream[(strip//n,0)]
    if (broken_wake-matrix[0,strip]).contains(0):
        raise ValueError('Omitted overlapping wake-side contribution survived')
    return dict(grid=[m,n],original_rows=size,verified_coefficients=size**2,
                direct_counts=count_sum(original_counts),
                direct_same_representatives_counts=count_sum([original_counts[i] for i in representatives]),
                shared_counts=vars(shared),direct_seconds=direct_seconds,
                shared_and_all_action_checks_seconds=shared_seconds,
                coefficients_gap_upper=upper(max_coeff),coefficient_ball_radius_upper=upper(max_width),
                directed_actions=cases,shared_edge_orientation_mutation_rejected=True,
                omitted_wake_side_rejected=True, uncertain_parity_rejected=True)


def probe_mesh(m,n):
    _,closed,segments,points=phase.geometry(m,n)
    topology=Topology(m,n,closed,segments)
    # Four adjacent strips per wing, include the two outermost near-tip segments.
    selected=[((w+1)*m-1)*n+j for w in range(2) for j in range(n-4,n)]
    case=[]
    for i in (m*n-1,2*m*n-1):
        q=points[i]
        counts=Counters()
        entries,ages,_=shared_row(topology,q,counts,selected)
        got=coefficients(topology,entries,ages,selected)
        expected=[]
        direct_counts=Counters()
        for j in selected:
            _,a,b=next(s for s in segments if s[0]==j)
            static=sum(phase.project(q,v,w) for v,w in phase.edges(closed[j]))
            expected.append(static+direct_age(q,a,b,direct_counts))
        cap=max(check_overlap(got[j],r) for j,r in zip(selected,expected,strict=True))
        case.append(dict(receiver=i,source_faces=selected,gap_upper=upper(cap),
                         shared_counts=vars(counts),direct_dynamic_calls=direct_counts.variable))
    return dict(grid=[m,n],cases=case)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode',choices=('pilot','probe','counts'))
    args=parser.parse_args()
    result=(pilot() if args.mode=='pilot' else probe_mesh(64,128) if args.mode=='probe'
            else [count_case(m,128) for m in (16,32,64)])
    print(json.dumps(result,indent=2,allow_nan=False))


if __name__=='__main__':
    main()
