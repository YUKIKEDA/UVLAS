import pychrono as ch
import pychrono.fea as fea
from fractions import Fraction
import json,sys as system
from pathlib import Path
from time import perf_counter
strain=Fraction(system.argv[1])
start=perf_counter()
N=4
sys=ch.ChSystemSMC()
sys.SetGravitationalAcceleration(ch.ChVector3d(0,0,0))
mesh=fea.ChMesh()
mesh.SetAutomaticGravity(False)
mat=fea.ChMaterialShellANCF(5.,200.,0.)
node={}
for j in range(N+1):
    for i in range(N+1):
        n=fea.ChNodeFEAxyzD(ch.ChVector3d(i/N,j/N,0.),ch.ChVector3d(0,0,1))
        if i==0:
            n.SetFixed(True)
        mesh.AddNode(n)
        node[i,j]=n
for j in range(N):
    for i in range(N):
        e=fea.ChElementShellANCF_3423()
        e.SetNodes(node[i,j],node[i+1,j],node[i+1,j+1],node[i,j+1])
        e.SetDimensions(1/N,1/N)
        e.AddLayer(0.02,0.,mat)
        mesh.AddElement(e)
sys.Add(mesh)
s=1+strain
p=100*s*(s*s-1)
for j in range(N+1):
    node[N,j].SetForce(ch.ChVector3d(float(p/(50*N*(2 if j in (0,N) else 1))),0,0))
sys.SetSolver(ch.ChSolverSparseLU())

analysis=ch.ChStaticNonLinearAnalysis()
analysis.SetMaxIterations(40)
analysis.SetResidualTolerance(1e-13)
analysis.SetVerbose(True)
begin=perf_counter()
ok=sys.DoStaticAnalysis(analysis)
end=perf_counter()
if not ok: raise RuntimeError('Failed static analysis')
data=[]
for (i,j),n in node.items():
    x=n.GetPos()
    expected=Fraction(i,N)*strain
    d=n.GetSlope1()
    z=Fraction(1,200)
    # Material point at zeta=1/2. Subtract the reference slope before adding.
    delta=Fraction(x.x)-Fraction(i,N)+z*Fraction(d.x)
    uy=Fraction(x.y)-Fraction(j,N)+z*Fraction(d.y)
    uz=Fraction(x.z)+z*(Fraction(d.z)-1)
    data.append(dict(i=i,j=j,ux=float(delta),uy=float(uy),uz=float(uz),
                     exact=[str(delta),str(uy),str(uz)],
                     dx=float(delta-expected)))
results=dict(strain=str(strain),nominal_pa=str(p),force_N=str(p/50),
             seconds_model_and_solve=end-start,seconds_solve=end-begin,
             observed=next(x for x in data if x['i']==3 and x['j']==1),
             max_abs_m=max(abs(x[q]) for x in data for q in ['dx','uy','uz']),
             nodes=data)
Path(system.argv[2]).write_text(json.dumps(results,indent=2)+'\n')
print(results['observed'],results['max_abs_m'])
if results['max_abs_m'] > 1e-12: raise RuntimeError('Nonuniform or incorrect displacement')
