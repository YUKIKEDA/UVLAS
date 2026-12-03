"""Verify the named four-drive product output stays in physical mirror order."""
from argparse import ArgumentParser
from hashlib import sha256
import json
import math
from pathlib import Path
from struct import pack


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def input_record(source):
    tokens={}
    for line in source.read_text().splitlines():
        fields=line.split()
        if len(fields)==2 and len(fields[0])==64:
            tokens[Path(fields[1]).name]=fields[0]
    return tokens


def read_result(path,m,n):
    x=json.loads(path.read_bytes())
    if x["case"]!=[5,m,n] or x["rows"]!=2*m*n or len(x["drives"])!=4:
        raise ValueError("Wrong drive count, geometry or original rows")
    observed=[]
    order=2*m*n
    for drive in x["drives"]:
        gamma=drive["circulation"]
        if len(gamma)!=order or len(drive["loads"])!=2:
            raise ValueError("Incomplete physical output")
        resid=drive["original_residual_l2_upper"]
        if not 0<=resid<1e-11:
            raise ValueError("Unresolved original residual")
        for i,words in enumerate(gamma):
            if len(words)!=4 or not all(map(math.isfinite,words)):
                raise ValueError("Invalid high/low representation")
            j=i//n*n+n-1-i%n
            if pack("!4d",*words)!=pack("!4d",*gamma[j]):
                raise ValueError("Unfolded original circulation lost even symmetry")
        for wing in drive["loads"]:
            if set(wing)!=set(("Fz","My")):
                raise ValueError("Wrong wing observation")
            for value in wing.values():
                if len(value)!=2 or any(len(box)!=4 or not all(map(math.isfinite,box))
                                       or box[2]<0 for box in value):
                    raise ValueError("Incomplete or nonfinite observation enclosure")
        observed.append({"original_residual_l2_upper":resid,"loads":drive["loads"]})
    return dict(case=x["case"],original_rows=order,verified_scalar_rhs_rows=4*order,
                result_sha256=digest(path),drives=observed)


def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("report",type=Path)
    p.add_argument("--m",type=int,default=64)
    p.add_argument("--n",type=int,default=128)
    p.add_argument("--start-record",type=Path)
    p.add_argument("--input-case",type=Path)
    p.add_argument("--age-starts",type=Path)
    a=p.parse_args()
    result=read_result(a.report,a.m,a.n)
    if a.start_record:
        original=input_record(a.start_record)
        for arg in (a.input_case,a.age_starts):
            if arg is None or original.get(arg.name)!=digest(arg):
                raise ValueError("Current Case or age rule differs from recorded product input")
        result["source_case_sha256"]=digest(a.input_case)
        result["age_starts_sha256"]=digest(a.age_starts)
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    main()
