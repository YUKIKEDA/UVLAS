"""Summarize four drives, two wings and two observables by grid direction."""
import argparse
import json
from pathlib import Path

import numpy as np

FAMILIES=("cosine","leading_square")
WINGS=("main","tail")
QUANTITIES=("Fz","My")
DRIVES=("main-heave","main-pitch","tail-heave","tail-pitch")


def values(row):
    a=np.asarray(row["loads"])
    return a[...,0]+1j*a[...,1]


def difference(a,b):
    amplitude=np.abs(np.abs(b)-np.abs(a))/np.abs(b)
    angles=np.angle(b/a,deg=True)
    return amplitude,angles


def main(series):
    entries=list(json.loads((series/"results.json").read_bytes()))
    indexed={(r["family"],*r["case"]):r for r in entries}
    if len(indexed)!=16 or any(r["core_radius_m"]!=1e-5 for r in entries):
        raise ValueError("Series grids missing or they use different cores")
    rows=[]
    summaries=[]
    for a in (0,5):
        keyed={}
        for f in FAMILIES:
            z4,z8,z16,zspan=[values(indexed[f,a,*g])
                             for g in ((4,16),(8,16),(16,16),(8,32))]
            p_amp,p_phase=difference(z4,z8)
            q_amp,q_phase=difference(z8,z16)
            s_amp,s_phase=difference(z8,zspan)
            p=np.abs(p_phase)
            q=np.abs(q_phase)
            theta=0.6*p/(0.6+p)
            if np.any(np.abs(zspan)==0) or np.any(p==0):
                raise ValueError("Pilot needs nonzero phase anchors for ratios")
            c_ratio=q/p
            summary=dict(angle=a,family=f,
                         chord_final_amplitude_max_percent=float(100*q_amp.max()),
                         chord_final_phase_max_deg=float(q.max()),
                         chord_first_phase_max_deg=float(p.max()),
                         chord_final_phase_ratio_min=float(c_ratio.min()),
                         chord_final_phase_ratio_max=float(c_ratio.max()),
                         chord_final_amplitude_gt_1pct=int(np.count_nonzero(q_amp>0.01)),
                         chord_final_phase_gt_0_6deg=int(np.count_nonzero(q>0.6)),
                         observed_geometric_threshold_failures=int(np.count_nonzero(q>theta)),
                         span_amplitude_max_percent=float(100*s_amp.max()),
                         span_phase_max_deg=float(np.abs(s_phase).max()),
                         span_amplitude_gt_1pct=int(np.count_nonzero(s_amp>0.01)),
                         span_phase_gt_0_6deg=int(np.count_nonzero(np.abs(s_phase)>0.6)))
            keyed[f]=dict(p=p,q=q,amp=q_amp,span_amp=s_amp,span_phase=s_phase,
                          ratio=c_ratio,theta=theta,p_amp=p_amp)
            summaries.append(summary)
        for w,wing in enumerate(WINGS):
            for q,quantity in enumerate(QUANTITIES):
                for d,drive in enumerate(DRIVES):
                    sets={}
                    for f,series in keyed.items():
                        v={k:float(x[w,q,d]) for k,x in series.items()}
                        sets[f]=v
                    rows.append(dict(angle=a,wing=wing,quantity=quantity,drive=drive,series=sets))
        summaries.append(dict(angle=a,
            leading_square_reduces_final_chord_phase=int(np.count_nonzero(
                keyed["leading_square"]["q"]<keyed["cosine"]["q"])),
            leading_square_reduces_final_chord_amplitude=int(np.count_nonzero(
                keyed["leading_square"]["amp"]<keyed["cosine"]["amp"]))))
    result=dict(
        scope="Finite positive-core diagnoses. No spatial continuum bound follows from these increments.",
        aggregate=summaries,rows=rows,
        worst_direct_wake_row_relative=max(r["direct_row_max_relative"] for r in entries),
        worst_residual_relative=max(max(r["original_l2_by_rule_max"]) for r in entries),
        worst_two_rule_relative=max(r["two_rule_load_difference_max"] for r in entries),
    )
    print(json.dumps(result,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("series",type=Path)
    main(p.parse_args().series)
