"""Compare product output with independent finite positive and ideal load disks."""
from argparse import ArgumentParser
import json
from pathlib import Path

from flint import acb, arb, ctx

ctx.prec = 96
WINGS = ("main","tail")
QUANTITIES = ("Fz","My")
DRIVES = ("main-heave","main-pitch","tail-heave","tail-pitch")


def body(path):
    report=json.loads(path.read_bytes())
    if report["case"] != [5,64,128]:
        raise ValueError("Wrong finite five-degree grid")
    return report


def numeric(x):
    return arb(float(x))


def enclosure(box):
    hi,lo,radius,exponent=box
    center=numeric(hi)+numeric(lo)
    radius=numeric(radius)
    if not center.is_finite() or not radius.is_finite() or not radius>=0:
        raise ValueError("Invalid product load enclosure")
    return (center * arb(2)**exponent, radius*arb(2)**exponent)


def disk(row):
    b=row["center"]
    center=acb(arb(b["real"]),arb(b["imag"]))
    width=arb(row["absolute_radius"]).upper()
    if not center.is_finite() or not width.is_finite() or not width>=0:
        raise ValueError("Invalid independent observation disk")
    return center,width


def limits(value, uncertainty, target, target_uncertainty):
    shift = (abs(value-target).upper()+uncertainty+target_uncertainty).upper()
    target_min=(abs(target).lower()-target_uncertainty).lower()
    out={"absolute_upper":str(shift)}
    if target_min > 0:
        relative=(shift/target_min).upper()
        out["relative_amplitude_upper"]=str(relative)
        if relative < 1:
            out["phase_degrees_upper"]=str((relative.asin()*180/arb.pi()).upper())
    return out


def main(args):
    product=body(args.product)
    positive,ideal=(body(path) for path in (args.positive,args.ideal))
    if positive["core_m"]!=1e-5 or ideal["core_m"]!=0.:
        raise ValueError("Reference cores differ from finite comparison")
    obs_p,obs_i=({(item["wing_quantity"],item["drive"]):disk(item)
                  for item in block["observations"]} for block in (positive,ideal))
    result=[]
    checked=set()
    for name,drive in zip(DRIVES,product["drives"],strict=True):
        if not numeric(drive["original_residual_l2_upper"])<arb("1e-11"):
            raise ValueError("Missing accepted product residual")
        for w,loads in zip(WINGS,drive["loads"],strict=True):
            for q in QUANTITIES:
                key=f"{w}_{q}",name
                links=obs_p[key],obs_i[key]
                a,b=map(enclosure,loads[q])
                product_value=acb(a[0],b[0])
                product_radius=(a[1]**2+b[1]**2).sqrt().upper()
                result.append({
                    "wing_quantity":key[0],"drive":name,
                    "product_vs_ideal":limits(product_value,product_radius,*links[1]),
                    "product_vs_positive":limits(product_value,product_radius,*links[0]),
                    "positive_vs_ideal":limits(*links[0],*links[1]),
                })
                checked.add(key)
    if checked!=set(obs_p) or checked!=set(obs_i) or len(result)!=16:
        raise ValueError("Incomplete four-drive, four-observable roster")
    target=next(x for x in result if x["wing_quantity"]=="tail_My" and x["drive"]=="main-pitch")
    limit=arb("81.521100726")
    finite_comparison=arb(target["product_vs_ideal"]["absolute_upper"]).upper()
    spatial_remaining=((limit-finite_comparison)/arb("1.01")).lower()
    print(json.dumps({"case":product["case"],"observations":result,
                      "tail_My_main_pitch_conditional_spatial_ceiling_Nm":str(spatial_remaining)},
                     indent=2))


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    for arg in ("product","positive","ideal"):
        p.add_argument(arg,type=Path)
    main(p.parse_args())
