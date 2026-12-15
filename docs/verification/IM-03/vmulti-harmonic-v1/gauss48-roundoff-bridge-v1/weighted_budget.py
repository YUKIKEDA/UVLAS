"""Propagate only the measured same-wing block through the retained dual weights."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from flint import acb,arb,ctx
import numpy as np

ctx.prec=96
CANDIDATE_SHA='1384db7ee392c273498688e16617d0c81fd147f44a08a0df0c5fcba69c2e8931'
MATRIX_SHA='5bed4574023ffad46005a4c5dcf18cca7cdf2c60dd0390f0fc77cee6631334be'
LOAD_SHA='8026aa60fac00a1075a2095956d063e35fa81224dc5dba20c535afbfe78e464b'
ROWS=tuple(4096+128*c+j for c in range(28,32) for j in range(32,48))
COLUMNS=tuple(8064+j for j in range(32,48))


def upper(value):
    return str(value.upper())


def mag(value):
    return abs(acb(arb(float(value.real)),arb(float(value.imag))))


def owned_rows(result):
    matrix=result['rows']
    if (result['grid'] != [0,32,128] or result['original_matrix_sha256'] != MATRIX_SHA
        or result['coefficient_count'] != 1024 or tuple(row['row'] for row in matrix) != ROWS):
        raise ValueError('Wrong measured original rows')
    for row in matrix:
        if tuple(item['column'] for item in row['coefficients']) != COLUMNS:
            raise ValueError('Wrong or missing measured source column')
    return matrix


def candidate(path):
    with np.load(path,allow_pickle=False) as arrays:
        x,z=(arrays[key] for key in ('x','z'))
    actual=sha256(x.astype('<c16',copy=False).tobytes()+z.astype('<c16',copy=False).tobytes()).hexdigest()
    if actual!=CANDIDATE_SHA or any(v.shape!=(8192,) or not np.isfinite(v).all() for v in (x,z)):
        raise ValueError('Wrong dual / primal candidate bytes')
    return x,z


def load(path):
    raw=path.read_bytes()
    if sha256(raw).hexdigest()!=LOAD_SHA:
        raise ValueError('Wrong archived tail My load')
    data=json.loads(raw)
    if data['case'] != [0,32,128] or data['motions'][1] != 'main-pitch' or data['quantities'][1] != 'My':
        raise ValueError('Wrong observable')
    re,im=data['loads'][1][1][1]
    return abs(acb(arb(re),arb(im))).lower()


def evaluate(measured,x,z,load_mag):
    g={j:mag(x[j]).upper() for j in COLUMNS}
    zmag={i:mag(z[i]) for i in ROWS}
    gmax=max(g.values())
    dual_increment=arb(0)
    direct_increment=arb(0)
    primal_bound=arb(0)
    records=[]
    for row in measured:
        i=row['row']
        l1=arb(row['l1_difference_upper']).upper()
        weighted=(l1*zmag[i]).upper()
        r=(sum(arb(c['total_coefficient_difference_upper']).upper()*g[c['column']]
               for c in row['coefficients'])).upper()
        direct=(r*zmag[i]).upper()
        dual_increment+=weighted
        direct_increment+=direct
        primal_bound=max(primal_bound,r)
        records.append(dict(row=i,whole_block_row_l1_upper=upper(l1),dual_candidate_magnitude=str(zmag[i]),
                            row_dual_weighted_l1_upper=upper(weighted),primal_row_residual_increment_upper=upper(r),
                            direct_load_increment_upper=upper(direct)))
    discrete_radius=(load_mag*(arb(36008)*arb.pi()/180_000_000).sin()).lower()
    worst=direct_increment.upper()
    angular=(worst/load_mag).asin()*180/arb.pi()
    return dict(block_rows=len(ROWS),block_columns=len(COLUMNS),
                reference_load_magnitude_lower=str(load_mag),reference_radius_for_0_036008_deg_lower=str(discrete_radius),
                source_strength_abs_max_upper=str(gmax),
                dual_defect_l1_increment_upper=upper(dual_increment),
                primal_residual_linfty_increment_upper=upper(primal_bound),
                direct_load_l1_row_bound_upper=upper(dual_increment*gmax),
                direct_load_entry_weighted_upper=upper(worst),
                direct_load_budget_fraction_upper=upper(worst/discrete_radius),
                direct_load_alone_angle_deg_upper=upper(angular),actual_measured_rows=records,
                scope='Only this measured block, retained approximate dual and primal. Excludes the unknown full dual correction and any other coefficient protection.')


def main():
    block,vectors,archive=map(Path,sys.argv[1:])
    matrix=owned_rows(json.loads(block.read_bytes()))
    x,z=candidate(vectors)
    result=evaluate(matrix,x,z,load(archive))
    result['candidate_bytes_sha256']=CANDIDATE_SHA
    result['matrix_bytes_sha256']=MATRIX_SHA
    result['archive_load_sha256']=LOAD_SHA
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
