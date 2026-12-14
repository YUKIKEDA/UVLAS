"""Independent residuals, pivot, interruption and parentage checks on actual inputs."""
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

import even_lu
import formal_lu
import recover


def run_case(out, a, rhs, loads, owner, panels=512, slabs=256):
    return even_lu.run(out, owner, len(a), lambda i, j: a[:, i:j], rhs, loads, panels, slabs)


def files(folder):
    return {p.name: recover.digest(p) for p in folder.iterdir()}


def reject(action):
    try:
        action()
    except ValueError:
        return
    raise ValueError("Invalid state was accepted")


def exact_entry(a, b, i, j):
    real, imag = Fraction(-int(i == j)), Fraction(0)
    for x, y in zip(a[i], b[:, j], strict=True):
        u, v, s, t = (Fraction.from_float(float(z)) for z in (x.real, x.imag, y.real, y.imag))
        real += u*s - v*t
        imag += u*t + v*s
    return float(abs(real)+abs(imag))


def check_outputs(out, a, rhs, loads):
    x, z = (np.load(out / f"{name}.npy", allow_pickle=False) for name in ("primal", "dual"))
    y = np.hstack([np.load(p, allow_pickle=False) for p in sorted(out.glob("inverse-*.npy"))])
    if np.finfo(np.longdouble).nmant < 63:
        raise ValueError("Extended accumulator unavailable")
    wide = a.astype(np.clongdouble)
    errors = {}
    for name, matrix, solution, expected in (
            ("primal", wide, x, rhs), ("dual", wide.T, z, loads),
            ("inverse", wide, y, np.eye(len(a)))):
        error = np.max(abs(matrix @ solution.astype(np.clongdouble) - expected))
        if not error < 1e-9:
            raise ValueError(f"Original {name} action failed: {error}")
        errors[name] = float(error)
    ids = [0, len(a)//2, len(a)-1]
    exact = max(exact_entry(a, y, i, j) for i in ids for j in ids)
    if not exact < 1e-9 or not exact_entry(a, y[:, ::-1], 0, 0) > .9:
        raise ValueError("Exact rational identity or column reversal control failed")
    return dict(n=len(a), errors=errors, exact_nine_max=exact,
                words_sha256=sha256(y.tobytes()).hexdigest())


def small_grid(repo, root):
    import assemble_positive as assembly
    import certify_dihedral as geometry
    assembly.M, assembly.N, assembly.SIZE, assembly.CORE = 8, 32, 512, 0.
    assembly.prepare(repo, 5)
    ref, wings, q, normals, b, panels, knots, te = assembly.STATE
    left = np.arange(512).reshape(-1, 32)[:, :16].ravel()
    right = np.arange(512).reshape(-1, 32)[:, :15:-1].ravel()
    raw = np.vstack([assembly.form(batch)[0] for batch in np.split(left, 8)])
    even = raw[:, left] + raw[:, right]
    _, _, _, _, _, load, *_ = geometry.geometry(repo, 8, 32)
    load = geometry.phase.centered(load).T
    out = root / "grid"
    out.mkdir()
    run_case(out, even, b[left], 2*load[left], "M8/N32")
    result = check_outputs(out, even, b[left], 2*load[left])
    solution = np.load(out/"primal.npy", allow_pickle=False)
    dual = np.load(out/"dual.npy", allow_pickle=False)
    gamma = np.empty_like(b)
    gamma[left] = gamma[right] = solution
    loads = np.vstack([ref.loads(w, g)[[2, 4]] for w, g in
                       zip(wings, np.split(gamma, 2), strict=True)])
    error = np.max(abs(loads - dual.T @ b[left]))
    # Independent original rows on each wing and side use all unpaired
    # wake edges rather than the stored even restriction.
    rows = [0, 31, 224, 255, 256, 287, 480, 511]
    direct = ref.ring_projection(q[rows], normals[rows], panels, 0.).astype(complex)
    direct[:, te] += ref.additive_wake(q[rows], normals[rows], wings, 0.,
                                        ref.subdivide(knots, 4), 48)
    residual = np.max(abs(direct @ gamma - b[rows]))
    if not (error < 1e-8 and residual < 1e-9):
        raise ValueError(f"Independent physical control failed: {error}, {residual}")
    return dict(**result, case="M8/N32", all_16_load_error=float(error),
                load_limit=1e-8, eight_original_row_error=float(residual))


def check_formal(repo, matrix, root):
    n = 512
    ticket = recover.digest(matrix / "ticket.json")
    path = matrix / "q-half-48.pending.npy"
    if not path.exists():
        path = matrix / "q-half-48.npy"
    # Fold each original row with the mirrored source index written explicitly.
    # Check all 32768 even columns of selected rows, including trailing edges.
    with path.open("rb") as stream:
        if stream.read(len(recover.npy_header())) != recover.npy_header():
            raise ValueError("Different formal layout")
        a = np.empty((n, n), dtype="<c16")
        for i in range(0, n, 64):
            block = stream.read(64 * recover.BYTES)
            receipt = json.loads((matrix / f"stored-{i:05}.json").read_bytes())
            if receipt != recover.receipt(i, block, ticket):
                raise ValueError("Formal block digest mismatch")
            original = np.frombuffer(block, dtype="<c16").reshape(64, 256, 256)
            folded = (original[:, :, :128] + original[:, :, :127:-1]).reshape(64, 32768)
            a[i:i+64] = folded[:, :n]
            if i == 0:
                for first in (0, 64, 16256, 16320, 32640, 32704):
                    for width in (1, 64):
                        if not np.array_equal(formal_lu.panel(path, 64, first, first+width),
                                              folded[:, first:first+width]):
                            raise ValueError("Mirror folding or release columns differ")
    generated = np.hstack([formal_lu.panel(path, n, i, i+64) for i in range(0, n, 64)])
    if generated.tobytes() != a.tobytes():
        raise ValueError("Different folded principal block")
    rhs, loads = formal_lu.right_sides(repo)
    # The leading 512 receivers are all on the main wing. Retain all four
    # physical input vectors; this is a prefix test, not a whole-grid solve.
    b, l = rhs[:n], loads[:n]
    clean, resume = root / "clean", root / "resume"
    clean.mkdir()
    resume.mkdir()
    owner = dict(id="formal-leading-block-only", matrix=sha256(a.tobytes()).hexdigest())
    run_case(clean, a, b, l, owner)
    result = check_outputs(clean, a, b, l)
    np.savez(root/"data.npz", a=a, b=b, l=l)
    def step(panels, slabs):
        subprocess.run([sys.executable, "-B", __file__, "step", str(root), str(panels), str(slabs)],
                       check=True)
    step(3, 0)
    initial = files(resume)
    step(8, 3)
    if not initial.items() <= files(resume).items():
        raise ValueError("Committed pivot panel changed")
    # One unsealed partial word file must not prevent resuming its slab.
    previous = files(resume)
    (resume / "inverse-00384.npy").write_bytes(b"interrupted")
    step(0, 1)
    if not previous.items() <= files(resume).items() or files(resume) != files(clean):
        raise ValueError("Separate-process recovery changed a sealed result")
    reject(lambda: run_case(resume, a, b, l, "wrong-parent"))
    def tamper(name):
        target = resume / name
        data = target.read_bytes()
        target.write_bytes(data[:-1]+bytes([data[-1] ^ 1]))
        reject(lambda: run_case(resume, a, b, l, owner))
        target.write_bytes(data)
    tamper("lu-00128.npy")
    tamper("inverse-00256.npy")
    return dict(**result, case="M128/N256 leading 512 only", committed_files=len(previous),
                restored_files=len(files(clean)), owner=owner)


def check(repo, matrix):
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        synthetic = []
        for n in (7, 65, 129, 257):
            rng = np.random.default_rng(n)
            def make(width):
                return rng.standard_normal((n, width)) + 1j*rng.standard_normal((n, width))
            a, b, l = make(n), make(4), make(4)
            a[0, 0] = 0
            stage = root / f"test-{n}"
            stage.mkdir()
            run_case(stage, a, b, l, "synthetic")
            if json.loads((stage / "lu-00000.json").read_bytes())["pivots"][0] == 0:
                raise ValueError("Forced interchange was not exercised")
            synthetic.append(check_outputs(stage, a, b, l))
        singular = root / "singular"
        singular.mkdir()
        reject(lambda: run_case(singular, np.zeros_like(a), b, l, "singular"))
        return dict(synthetic=synthetic, physical=small_grid(repo, root),
                    formal_tile=check_formal(repo, matrix, root),
                    controls=["swap inverse columns", "wrong owner", "changed LU", "changed inverse",
                              "singular pivot"], tolerance=1e-9)


if __name__ == "__main__":
    if sys.argv[1] == "step":
        folder = Path(sys.argv[2])
        with np.load(folder/"data.npz", allow_pickle=False) as data:
            a = data["a"]
            owner = dict(id="formal-leading-block-only", matrix=sha256(a.tobytes()).hexdigest())
            run_case(folder/"resume", a, data["b"], data["l"], owner, int(sys.argv[3]), int(sys.argv[4]))
    else:
        print(json.dumps(check(Path(sys.argv[1]), Path(sys.argv[2])), indent=2))
