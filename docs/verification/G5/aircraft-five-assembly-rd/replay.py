"""Separate local numerical variation from contraction and scatter order."""

import ast
import hashlib
import inspect
import json
import os
import sys
from pathlib import Path
from unittest.mock import patch

import cells
import coupled
import numpy as np

seen = {}
line_ids = {}


def log(label, arr):
    seen.setdefault(label, []).append(hashlib.sha256(np.asarray(arr).tobytes()).hexdigest())


def aligned(arr, shift):
    out = np.empty(arr.size + 8)
    begin = ((shift - out.ctypes.data) % 64) // 8
    target = out[begin : begin + arr.size].reshape(
        arr.shape, order="F" if arr.flags.f_contiguous else "C"
    )
    assert target.ctypes.data % 64 == shift
    target[...] = arr
    return target


def multiply(line, a, b):
    c = a @ b
    key = f"{line}: {line_ids[line]}"
    for tag, arr in [("a", a), ("b", b), ("c", c)]:
        log(key + ":" + tag, arr)
    if line_ids[line].startswith(("nodes[", "x.ravel")):
        for align in (0, 8, 16, 32):
            y = aligned(a, align) @ aligned(b, align)
            seen[f"{key}:align{align}"] = y.tolist()
        seen[f"{key}:invert"] = (a[::-1].copy() @ b[::-1].copy()).tolist()
    return c


def power(key, a, b):
    log(key + " left", a)
    log(key + " right", b)
    if os.getenv("STABLE") == "1" and np.isscalar(b):
        assert b == 3
        result = a * a * a
    else:
        result = a**b
    if np.isscalar(b):
        for shift in (0, 8, 16, 32):
            buffer = aligned(np.zeros((len(a), 3)), shift)
            buffer[:, 2:] = a
            flag = np.count_nonzero(buffer[:, 2:] ** 3 != result)
            seen.setdefault("cube" + str(shift), []).append(int(flag))
    log(key + " result", result)
    return result


def watch(here, **kwargs):
    for name, arr in kwargs.items():
        log(here + ":" + name, arr)


class Trace(ast.NodeTransformer):
    def visit_BinOp(self, node):
        if isinstance(node.op, ast.Pow) and "m.basis" not in ast.unparse(node):
            return ast.Call(
                ast.Name("power", ast.Load()),
                [ast.Constant(ast.unparse(node)), node.left, node.right],
                [],
            )
        if isinstance(node.op, ast.MatMult):
            line_ids[node.lineno] = ast.unparse(node)
            self.generic_visit(node)
            return ast.Call(
                ast.Name("multiply", ast.Load()),
                [ast.Constant(node.lineno), node.left, node.right],
                [],
            )
        return self.generic_visit(node)

    def visit_AugAssign(self, node):
        self.generic_visit(node)
        base = node.target
        while isinstance(base, ast.Subscript):
            base = base.value
        expr = ast.unparse(base)
        return [node, ast.parse(f'watch("sum{node.lineno}",{expr}={expr})').body[0]]


def run(order):
    tree = ast.parse(inspect.getsource(coupled))
    tree.body = [n for n in tree.body if isinstance(n, ast.FunctionDef)]
    context = dict(vars(coupled), multiply=multiply, watch=watch, power=power)
    exec(compile(ast.fix_missing_locations(Trace().visit(tree)), "trace", "exec"), context)
    args = [Path(os.environ[x]) for x in ("strip", "common", "whole", "retain")]
    args[-1] /= "joint"
    with patch.object(cells, "projected", coupled.projected):
        salt = [np.empty(4096 + i) for i in range(int(os.getenv("BLOCKS", "0")))]
        assert all(a.size >= 4096 for a in salt)
        result = context["action_test"](*args, order)
    assert result["pass"]
    print(json.dumps(dict(seen, result=result), allow_nan=False))


def compare(a, b):
    diff = {}
    for k, v in a.items():
        if ":align" in k or ":invert" in k or k == "result" or k.startswith("cube"):
            continue
        assert len(v) == len(b[k])
        ids = [i for i, n in enumerate(v) if n != b[k][i]]
        diff[k] = [len(v), len(ids), ids[:3]]
    examples = {k: v for k, v in a.items() if ":align" in k or ":invert" in k}
    return {
        "digest_counts": diff,
        "cubes": {k: [sum(a[k]), sum(b[k])] for k in a if k.startswith("cube")},
        "examples": examples,
        "first": a["result"],
        "second": b["result"],
    }


if __name__ == "__main__":
    if len(sys.argv) == 2:
        run(int(sys.argv[1]))
    else:
        data = compare(*(json.loads(Path(path).read_text()) for path in sys.argv[1:]))
        print(json.dumps(data, indent=2))
