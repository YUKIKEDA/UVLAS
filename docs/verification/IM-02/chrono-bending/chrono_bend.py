import json
import sys as system
from fractions import Fraction
from pathlib import Path
from time import perf_counter

import numpy as np
import pychrono as ch
import pychrono.fea as fea

p = Fraction(system.argv[1])
# Optional thickness and layer moduli are also used by the refinement series.
thickness = Fraction(system.argv[4]) if len(system.argv) > 4 else Fraction(1, 50)
stack = system.argv[5] if len(system.argv) > 5 else "uniform"
assert thickness > 0 and stack in ("uniform", "split", "soft", "stiff")
start = perf_counter()
N = int(system.argv[3])
assert N > 0 and N % 2 == 0
sys = ch.ChSystemSMC()
sys.SetGravitationalAcceleration(ch.ChVector3d(0, 0, 0))
mesh = fea.ChMesh()
mesh.SetAutomaticGravity(False)
mat = fea.ChMaterialShellANCF(5.0, 200.0, 0.0)
core = mat
if stack in ("soft", "stiff"):
    core = fea.ChMaterialShellANCF(5.0, 100.0 if stack == "soft" else 400.0, 0.0)
node = {}
for j in range(N + 1):
    for i in range(N + 1):
        n = fea.ChNodeFEAxyzD(ch.ChVector3d(i / N, j / N, 0.0), ch.ChVector3d(0, 0, 1))
        if i == 0:
            n.SetFixed(True)
        mesh.AddNode(n)
        node[i, j] = n
for j in range(N):
    for i in range(N):
        e = fea.ChElementShellANCF_3423()
        e.SetNodes(node[i, j], node[i + 1, j], node[i + 1, j + 1], node[i, j + 1])
        e.SetDimensions(1 / N, 1 / N)
        if stack == "uniform":
            e.AddLayer(float(thickness), 0.0, mat)
        else:
            for layer, share in ((mat, 4), (core, 2), (mat, 4)):
                e.AddLayer(float(thickness / share), 0.0, layer)
        mesh.AddElement(e)
sys.Add(mesh)

for j in range(N + 1):
    node[N, j].SetForce(ch.ChVector3d(0, 0, float(p * thickness / (N * (2 if j in (0, N) else 1)))))
sys.SetSolver(ch.ChSolverSparseLU())

analysis = ch.ChStaticNonLinearAnalysis()
analysis.SetMaxIterations(160 if stack in ("split", "stiff") else 40)
analysis.SetResidualTolerance(1e-13)
analysis.SetVerbose(True)
begin = perf_counter()
ok = sys.DoStaticAnalysis(analysis)
end = perf_counter()
if not ok:
    raise RuntimeError("Failed static analysis")
n = node[N, N // 2]
x = n.GetPos()
result = dict(
    pressure=str(p),
    divisions=N,
    tip=[x.x - 1, x.y - 0.5, x.z],
    solve=end - begin,
    model_solve=end - start,
)
if len(system.argv) > 4:
    result.update(thickness=str(thickness), stack=stack)
# Sum reactions at the two fixed corners of each element touching the clamp.
origin = np.array([2.0, 1.0, 3.0])
support = np.zeros(6)
for j in range(N):
    fi = ch.ChVectorDynamicd(24)
    mesh.GetElement(N * j).ComputeInternalForces(fi)
    for k, y in ((0, j / N), (3, (j + 1) / N)):
        r = -np.array([fi[6 * k + a] for a in range(6)])
        support[:3] += r[:3]
        support[3:] += np.cross(np.array([0.0, y, 0.0]) - origin, r[:3]) + np.cross(
            [0.0, 0.0, 1.0], r[3:]
        )
result["support"] = support.tolist()
centroid = np.average(
    [[node[N, j].GetPos().x, node[N, j].GetPos().y, node[N, j].GetPos().z] for j in range(N + 1)],
    axis=0,
    weights=[1] + [2] * (N - 1) + [1],
)
result["centroid"] = centroid.tolist()
expected = np.array([0.0, 0.0, -float(p * thickness)])
if len(system.argv) == 7:
    from balance import diagnose

    diagnose(mesh, node, N, origin, support, expected, centroid, system.argv[6])
if len(system.argv) > 4:
    print(
        "balance",
        max(map(float, abs(support[:3] - expected))),
        max(map(float, abs(support[3:] - np.cross(centroid - origin, expected)))),
        flush=True,
    )
assert np.max(abs(support[:3] - expected)) < 1e-13
assert np.max(abs(support[3:] - np.cross(centroid - origin, expected))) < 1e-13
Path(system.argv[2]).write_text(json.dumps(result, indent=2) + "\n")
print(result)
