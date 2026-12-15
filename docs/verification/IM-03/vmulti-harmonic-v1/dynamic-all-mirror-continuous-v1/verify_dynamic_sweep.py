"""Independently audit the static/dynamic ownership and the matrix row budget."""
import argparse
from decimal import Decimal, localcontext
from hashlib import sha256
import json
from pathlib import Path
import re

N=128
SIZE=8192
BUDGET=Decimal("7.18475e-5")
EACH_RELEASE=256
FIELD=re.compile(r"\[([-+0-9.eE]+) \+/- ([0-9.eE+-]+)\]")


def upper(text):
    ball=FIELD.fullmatch(text)
    if ball:
        return Decimal(ball.group(1))+Decimal(ball.group(2))
    return Decimal(text)


def mirror(row):
    chord,col=divmod(row,N)
    return chord*N+(N-1-col)


def observed_map(static_records):
    expected={k*N+j for k in range(64) for j in range(64)}
    if len(static_records)!=4096:
        raise ValueError("Static record does not cover all representative rows")
    static={}
    for a,b in static_records:
        if a[0] not in expected or b[0]!=mirror(a[0]):
            raise ValueError("Static record lost original row correspondence")
        expected.remove(a[0])
        for item in (a,b):
            if len(item)!=6 or type(item[1]) is not float:
                raise ValueError("Missing independent static row bound")
            static[item[0]]=Decimal.from_float(item[1])
    if expected or len(static)!=SIZE:
        raise ValueError("Missing static row owner")
    return static


def account(dynamic_records,static,permit_full):
    seen=set()
    coefficients=0
    maxvalues={}
    max_total=Decimal(0)
    max_total_row=None
    max_analytic=Decimal(0)
    for record in dynamic_records:
        i,j=record["row"],record["mirror"]
        if not (0<=i<SIZE and i%N<N//2 and j==mirror(i) and {i,j}.isdisjoint(seen)):
            raise ValueError("Incorrect dynamic mirrored owner")
        seen.update((i,j))
        if (record["near_individual_columns"]+record["near_box_columns"]!=EACH_RELEASE
                or record["moving_edge_node_calls"]<=0):
            raise ValueError("Incomplete released column schedule")
        coefficients+=2*EACH_RELEASE
        remainder=upper(record["total_analytic_l1_upper"])
        max_analytic=max(max_analytic,remainder)
        if len(record["dynamic_plus_addition_l1_upper"])!=2:
            raise ValueError("Missing dynamic/addition bound")
        for side,(row,item) in enumerate(zip((i,j),record["dynamic_plus_addition_l1_upper"],strict=True)):
            value=upper(item)
            if not (value.is_finite() and value>=remainder>=0):
                raise ValueError("Dynamic receipt dropped the analytic remainder")
            combined=static[row]+value
            if combined>BUDGET:
                raise ValueError("Combined row exceeded the acceptance allowance")
            if combined>max_total:
                max_total=combined
                max_total_row=row
            if side not in maxvalues or value>maxvalues[side][1]:
                maxvalues[side]=(row,value)
    if permit_full and (len(seen)!=SIZE or coefficients!=SIZE*EACH_RELEASE):
        raise ValueError("Full dynamic coverage is incomplete")
    return dict(checked_rows=len(seen),checked_release_coefficients=coefficients,
                largest_dynamic_plus_addition=[(k,str(v)) for k,v in maxvalues.values()],
                max_analytic_age_row_l1_upper=str(max_analytic),
                largest_combined_row=[max_total_row,str(max_total)],
                ample_margin_lower=str(BUDGET-max_total))


def controls(records,static):
    bad=[dict(r) for r in records]
    bad[0]["mirror"]=bad[0]["row"]
    try:
        account(bad,static,False)
    except ValueError as exc:
        if str(exc)!="Incorrect dynamic mirrored owner":
            raise
    else:
        raise ValueError("Mistaken mirrored dynamic control was accepted")
    bad=[dict(r) for r in records]
    bad[0]["near_box_columns"]-=1
    try:
        account(bad,static,False)
    except ValueError as exc:
        if str(exc)!="Incomplete released column schedule":
            raise
    else:
        raise ValueError("Missing release column control was accepted")
    bad=[dict(r) for r in records]
    bad[0]["dynamic_plus_addition_l1_upper"]=["0","0"]
    try:
        account(bad,static,False)
    except ValueError as exc:
        if str(exc)!="Dynamic receipt dropped the analytic remainder":
            raise
    else:
        raise ValueError("Omitted analytic profile control was accepted")


def main(dynamic_root,static_root,mode):
    static_bytes=(static_root/"numeric.json").read_bytes()
    static_summary=json.loads((static_root/"summary.json").read_bytes())
    dynamic_bytes=(dynamic_root/"numeric.json").read_bytes()
    dynamic_summary=json.loads((dynamic_root/"summary.json").read_bytes())
    static_sha=sha256(static_bytes).hexdigest()
    dynamic_sha=sha256(dynamic_bytes).hexdigest()
    if (static_sha!=static_summary["rows_sha256"] or dynamic_sha!=dynamic_summary["dynamic_numeric_sha256"]
            or static_sha!="ab62b93ceb2f7b99a93d9d9bbe4444269b89dbca0015f48e5e57283934acbaa7"):
        raise ValueError("Changed static or dynamic raw numerical receipt")
    with localcontext() as ctx:
        ctx.prec=95
        static=observed_map(json.loads(static_bytes))
        records=json.loads(dynamic_bytes)
        bound=account(records,static,mode=="full")
        controls(records,static)
        bound["static_left_dynamic_plus_addition_budget"]=str(BUDGET-max(static.values()))
        bound["wrong_mirror_missing_column_missing_remainder_controls"]=3
        if [
            (r,upper(v)) for r,v in dynamic_summary["max_dynamic_plus_addition_l1_upper"]
        ]!=[(r,Decimal(v)) for r,v in bound["largest_dynamic_plus_addition"]]:
            raise ValueError("Independent dynamic maximum differs")
    if bound["checked_rows"]!=dynamic_summary["original_rows"]:
        raise ValueError("Independent rows and reported rows differ")
    if bound["checked_release_coefficients"]!=dynamic_summary["exact_all_release_coefficients_checked"]:
        raise ValueError("Independent release count and report differ")
    print(json.dumps(dict(verified_dynamic_sha256=dynamic_sha,verified_static_sha256=static_sha,
                          **bound),indent=2))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dynamic",type=Path)
    parser.add_argument("static",type=Path)
    parser.add_argument("mode",choices=["pilot","full"])
    args=parser.parse_args()
    main(args.dynamic,args.static,args.mode)
