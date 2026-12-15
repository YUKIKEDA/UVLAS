"""Recalculate the finite core difference from two certified observation sets."""
from argparse import ArgumentParser
import json
from pathlib import Path

from compare_u import DRIVES, QUANTITIES, WINGS, body, disk, limits


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("positive",type=Path)
    p.add_argument("ideal",type=Path)
    args=p.parse_args()
    positive,ideal=(body(path) for path in (args.positive,args.ideal))
    if positive["core_m"]!=1e-5 or ideal["core_m"]!=0.:
        raise ValueError("Reference cores differ from finite comparison")
    by_source=[{(s["wing_quantity"],s["drive"]):disk(s) for s in block["observations"]}
               for block in (positive,ideal)]
    expected={(f"{wing}_{quantity}",drive) for wing in WINGS for quantity in QUANTITIES
              for drive in DRIVES}
    if any(set(rows)!=expected for rows in by_source):
        raise ValueError("Incomplete four-drive, four-observable reference")
    rows=[dict(wing_quantity=name,drive=motion,**limits(*pos,*by_source[1][name,motion]))
          for (name,motion),pos in by_source[0].items()]
    print(json.dumps({"case":positive["case"],"observations":rows},indent=2))


if __name__=="__main__":
    main()
