"""Independent accounting for the completed static sweep."""
import argparse
from decimal import Decimal, localcontext
from fractions import Fraction
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np

FIELDS=("static_l1","nonrelease_static_l1","release_static_l1","round_final_l1","static_and_final_l1")
BUDGET=Decimal("7.18475e-5")
TOTAL=8192
SPAN=128


def inspect_numeric(full_raw, pilot_raw, report):
    pairs=json.loads(full_raw)
    pilots=json.loads(pilot_raw)
    total_static=0
    primary_expected={k*SPAN+j for k in range(64) for j in range(SPAN//2)}
    observed={}
    for pair in pairs:
        if not isinstance(pair,list) or len(pair)!=2:
            raise ValueError("Non-pair entry")
        primary,other=pair
        if primary[0] not in primary_expected:
            raise ValueError("Out-of-range or repeated representative")
        primary_expected.remove(primary[0])
        mirror=primary[0]//SPAN*SPAN+SPAN-1-primary[0]%SPAN
        if other[0]!=mirror:
            raise ValueError("Incorrect mirrored row")
        observed[primary[0]]=pair
        for row in pair:
            if len(row)!=1+len(FIELDS) or any(type(x) is not float or not math.isfinite(x) or x<0 for x in row[1:]):
                raise ValueError("Invalid or missing bounded component")
            static,nonrelease,release,final,combined=map(Decimal.from_float,row[1:])
            for approximate,reference in ((static,nonrelease+release),(combined,static+final)):
                if abs(approximate-reference)>Decimal("3e-15")*reference:
                    raise ValueError("Inconsistent static row components")
            total_static+=1
    if primary_expected or total_static!=TOTAL or len(pilots)!=64:
        raise ValueError("Incomplete sweep or pilot")
    for p in pilots:
        if observed[p[0][0]]!=p:
            raise ValueError("Full result differs from completed pilot subset")
    if report["rows_sha256"]!=sha256(full_raw).hexdigest():
        raise ValueError("Full numeric bytes changed")
    if report["static_coefficients_including_mirrored_rows"]!=TOTAL**2:
        raise ValueError("Incorrect static accounting")
    if report["stored_nonrelease_value_checks"]!=TOTAL*(TOTAL-2*SPAN):
        raise ValueError("Incorrect frozen nonrelease accounting")
    if report["release_coefficient_static_and_final_enclosures"]!=TOTAL*(2*SPAN):
        raise ValueError("Incorrect frozen release accounting")
    for k,key in enumerate(FIELDS,start=1):
        for s,side in enumerate(("representative","mirror")):
            maximum=max((p[s] for p in pairs),key=lambda p:p[k])
            if [maximum[0],maximum[k]]!=report["maxima"][key][side]:
                raise ValueError("Incorrect reported row maximum")
    used=max(Decimal.from_float(x[-1]) for pair in pairs for x in pair)
    if used>=BUDGET:
        raise ValueError("No remaining uniform dynamic budget")
    return BUDGET-used


def controls(full_raw,pilot_raw,summary):
    data=json.loads(full_raw)
    data[0][1][0]=data[0][0][0]
    try:
        inspect_numeric(json.dumps(data).encode(),pilot_raw,summary)
    except ValueError as exc:
        if str(exc)!="Incorrect mirrored row":
            raise
    else:
        raise ValueError("Mirrored owner corruption went unnoticed")
    data=json.loads(full_raw)
    del data[0][0][-2]
    try:
        inspect_numeric(json.dumps(data).encode(),pilot_raw,summary)
    except ValueError as exc:
        if str(exc)!="Invalid or missing bounded component":
            raise
    else:
        raise ValueError("Missing addition component went unnoticed")


def round_cell_checks(summary, archive):
    row_data=summary["maxima"]["round_final_l1"]
    columns=np.r_[3968:4096,8064:8192]
    q=np.load(archive,mmap_mode="r",allow_pickle=False)
    for row,bound in row_data.values():
        exact=sum(Fraction.from_float(math.ulp(float(value))) for value in q[row,columns].real)/2
        estimate=Fraction.from_float(bound)
        if not exact <= estimate <= exact*(1+Fraction(1,10**14)):
            raise ValueError("Independent output-cell arithmetic differs from proof")


def main(full,pilot,archive):
    numeric=(full/"numeric.json").read_bytes()
    numeric_pilot=(pilot/"numeric.json").read_bytes()
    summary=json.loads((full/"summary.json").read_bytes())
    with localcontext() as ctx:
        ctx.prec=85
        remainder=inspect_numeric(numeric,numeric_pilot,summary)
        controls(numeric,numeric_pilot,summary)
    round_cell_checks(summary,archive)
    print(json.dumps(dict(exact_remaining_uniform_dynamic_decimal=str(remainder),
                          verified_numeric_sha256=sha256(numeric).hexdigest(),
                          omitted_last_addition_and_mirrored_id_controls=2),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("full",type=Path)
    p.add_argument("pilot",type=Path)
    p.add_argument("archive",type=Path)
    args=p.parse_args()
    main(args.full,args.pilot,args.archive)
