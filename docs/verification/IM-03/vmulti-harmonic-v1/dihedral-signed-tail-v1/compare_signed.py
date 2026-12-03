"""Decide the same-physics finite-grid span repeat against a 1% amplitude band."""
import argparse
import json
from pathlib import Path

from flint import arb

from combine_positive import read
from compare_axes import increment
from summary import magnitude


def main(root):
    a,b=[read(root/f"m16n{n}.json") for n in (64,128)]
    if a["case"]!=[5,16,64] or b["case"]!=[5,16,128]:
        raise ValueError("Span comparison changed angle or chord")
    rows=[]
    for x,y in zip(a["observations"],b["observations"],strict=True):
        fields=("wing_quantity","drive")
        if any(x[k]!=y[k] for k in fields):
            raise ValueError("Changed observation ownership")
        observed,angle,_=increment(x,y)
        lower=arb(observed["signed_amplitude_relative_percent"]["lower"]).lower()
        upper=arb(observed["signed_amplitude_relative_percent"]["upper"]).upper()
        margin=abs(lower.union(upper))
        verdict="inside" if margin.upper()<1 else ("outside" if margin.lower()>1 else "crosses")
        rows.append(dict(**{k:x[k] for k in fields},relative=observed,amplitude_one_percent_band=verdict,
                         phase_0p6_deg_band=angle.upper()<arb("0.6")))
    if len(rows)!=16:
        raise ValueError("Expected all sixteen loads")
    maximum_amp=max(rows,key=lambda r:magnitude(r["relative"]["signed_amplitude_relative_percent"]))
    maximum_phase=max(rows,key=lambda r:magnitude(r["relative"]["signed_phase_deg"]))
    levels={k:sum(r["amplitude_one_percent_band"]==k for r in rows)
            for k in ("inside","crosses","outside")}
    print(json.dumps(dict(cases=[a["case"],b["case"]],observations=rows,amplitude_band_counts=levels,
                          absolute_max_amplitude_observation=maximum_amp,
                          absolute_max_phase_observation=maximum_phase),indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    main(p.parse_args().root)
