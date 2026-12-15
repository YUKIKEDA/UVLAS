"""Compare unsymmetrized edge sums on a cross refinement and both endpoints."""

import json

import coefficients
import recover


def probe(m, n):
    coefficients.configure(m, n)
    context = recover.context(coefficients.REPO)
    selected = recover.PROBES
    block = recover.assemble(context, selected)
    result = recover.check_rows(context, block)
    if result["columns"] != 2 * m * n or len(set(result["receivers"])) != 10:
        raise ValueError("Wrong control size")
    return {
        "case": [5, m, n],
        "matrix_bytes": recover.ROWS * recover.BYTES + len(recover.npy_header()),
        "controls": result,
    }


if __name__ == "__main__":
    print(
        json.dumps(
            [probe(m, n) for m, n in [(64, 128), (128, 128), (64, 256), (128, 256)]], indent=2
        )
    )
