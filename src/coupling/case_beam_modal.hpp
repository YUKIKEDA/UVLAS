#pragma once

#include "case_beam_loaded_startup.hpp"

#include <uvlas/numerics/eigen_generalized.hpp>

namespace uvlas::coupling::detail {

/// Owned undamped algebraic result. The basis rows follow the listed original endpoint coordinates.
/// The original matrices retain all twelve rows, including reactions' coordinate directions.
struct CaseBeamRestSpectrum {
    CaseBeamRestOperators original;
    core::PlannedBuffer<std::size_t> free_coordinates;
    numerics::PrecisionBuffer<double> eigenvalues, basis;
    double residual_upper, normalization_upper, orthogonality_upper;
    numerics::eigen::GeneralizedPhysicalCoverageUnresolved physical_coverage;
};

/// Solve K phi = lambda M phi for the complete free subspace of an accepted rest beam.
/// Only exact fixed Cartesian supports and retained TwoWord output are admitted here.
[[nodiscard]] core::Result<CaseBeamRestSpectrum> solve_case_beam_rest_modes(
    const io::SiCase&, const CaseBeamLoadedInitial&, const CaseBeamReference&,
    const CaseBeamConstitutiveReference&, CaseBeamMassGenerations,
    const numerics::eigen::GeneralizedRequest&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&, std::uint64_t interval_steps,
    CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
