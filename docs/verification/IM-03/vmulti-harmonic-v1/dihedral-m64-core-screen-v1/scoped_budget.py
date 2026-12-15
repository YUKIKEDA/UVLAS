"""Quantify the reference-side room without assigning a new core budget."""
import argparse
import json
from pathlib import Path

from flint import arb

import combine_positive as bound

BASE=Path("docs/verification/IM-03/vmulti-harmonic-v1")


def main(repo,screen_file):
    card=bound.read(screen_file)
    evidence_dir=repo/BASE/"dihedral-m64-even-chord-v1"
    target=bound.read(evidence_dir/"result.json")
    context=bound.read(evidence_dir/"conditional-budget.json")
    if target["archive_sha256"]!=card["ideal_archive_sha256"] or target["case"]!=card["case"]:
        raise ValueError("Core screen used a different archived target")
    records=card["sampled_full_rows"]
    ideal_radius=bound.upper(target["observation"]["finite_radius"])
    budget=arb(context["candidate_m64_spatial_plus_other_after_known_cutoff_rhs_nm"]).lower()
    scalar_gate=(1/bound.upper(card["ideal_inverse_original_even_upper"])).lower()
    forcing_max=max(records,key=lambda row:bound.upper(row["ideal_circulation_core_forcing_abs_upper"]))
    resolution=max((bound.upper(row["core_archive_continuum_l1_upper"]),row["original_row"]) for row in records)
    scaled=max((arb(row["diagonal_rescaling_neumann_factor_lower"]).lower(),row["original_row"])
               for row in records)
    report=dict(case=card["case"],ideal_finite_observation_radius_upper_nm=str(ideal_radius),
                no_space_or_center_gap_example_only_remaining_disk_bound_nm=str((budget-ideal_radius).lower()),
                chosen_conditional_budget_rhs_nm=str(budget),unweighted_ideal_inverse_sufficient_delta_m_inverse=str(scalar_gate),
                sampled_original_rows=card["enclosed_original_rows"],
                positive_sampled_original_row_l1_width_upper=[resolution[1],str(resolution[0])],
                sampled_forcing_abs_upper_mps=forcing_max["ideal_circulation_core_forcing_abs_upper"],
                forcing_original_row=forcing_max["original_row"],
                best_sampled_refutation_of_diagonal_rescaling=[scaled[1],str(scaled[0])],
                formal_comparison_coverage=dict(representative_rows=8192,original_rows=16384,
                    original_columns=16384,lead_release_columns=256,representative_static_coefficients=134217728,
                    representative_release_coefficients=2097152,standalone_half_archive_bytes=2147483776,
                    grouped_full_matrix_storage_bytes_lower=8589934592))
    print(json.dumps(report,indent=2))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("repo",type=Path)
    p.add_argument("screen_file",type=Path)
    a=p.parse_args()
    main(a.repo,a.screen_file)
