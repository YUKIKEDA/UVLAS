#pragma once

#include "case_beam_loaded_startup.hpp"
#include "case_beam_weld.hpp"

#include <uvlas/numerics/eigen_generalized.hpp>

namespace uvlas::coupling::detail {

/// Owned undamped algebraic result. The basis rows follow the listed original endpoint coordinates.
/// The original matrices retain every row, including reactions' coordinate directions.
template <class Original>
struct BeamRestSpectrum {
    Original original;
    core::PlannedBuffer<std::size_t> free_coordinates;
    numerics::PrecisionBuffer<double> eigenvalues, basis;
    double residual_upper{}, normalization_upper{}, orthogonality_upper{};
    numerics::eigen::GeneralizedPhysicalCoverageUnresolved physical_coverage;
};

using CaseBeamRestSpectrum = BeamRestSpectrum<CaseBeamRestOperators>;
using CaseBeamWeldSpectrum = BeamRestSpectrum<CaseBeamWeldRest>;

/// Explicit rigid attachment to the last member's end at zero stress.
/// The caller supplies symmetric reduced shell operators, packed by lower
/// rows. Interior coordinates are translations in metres in the caller's
/// fixed homogeneous chart. Mass prepends the end's world translation and
/// right rotation to these coordinates; stiffness has no rigid rows.
struct PgBeamRestAttachment {
    numerics::linear::Context context;
    core::EvaluationTarget endpoint;
    structure::detail::BeamReferenceFrame frame;
    std::size_t interior_order;
    std::span<const BeamMassInterval> stiffness, mass;
};

/// Rows after the free beam coordinates follow the supplied interior chart.
/// The two owned reduced operators retain the joint contributions and a
/// bound on the absolute coefficient error row sums in physical units.
struct PgBeamRestSpectrum : CaseBeamWeldSpectrum {
    numerics::linear::Context context;
    core::EvaluationTarget endpoint;
    numerics::PrecisionBuffer<double> stiffness, mass;
    core::PlannedBuffer<double> stiffness_error, mass_error;
    core::PlannedBuffer<CaseBeamWeldTangent> clamp_reactions;
};

[[nodiscard]] core::Result<PgBeamRestSpectrum> solve_pg_beam_rest_modes(
    const io::SiCase&, std::span<const CaseBeamWeldMember>, std::span<const core::EvaluationTarget>,
    CaseBeamMassGenerations, const PgBeamRestAttachment&,
    const numerics::eigen::GeneralizedRequest&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&, std::uint64_t interval_steps,
    CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

/// Undamped K/M spectrum at a solved conservative axial equilibrium at
/// time zero. The context and targets must identify the solved trials, not
/// their undeformed inputs. C stays in the immutable equilibrium owner.
struct CaseBeamPreloadSnapshot {
    core::PlannedBuffer<CaseBeamWeldRest::Block> stiffness, mass;
    core::PlannedBuffer<std::optional<core::EvaluationTarget>> targets;
};
struct CaseBeamPreloadSpectrum : BeamRestSpectrum<CaseBeamPreloadSnapshot> {
    // World wrench on the beam per returned modal column. Encloses the
    // original fixed rows for the retained words, not the exact eigensolution.
    core::PlannedBuffer<CaseBeamWeldTangent> clamp_reactions;
};

[[nodiscard]] core::Result<CaseBeamPreloadSpectrum>
solve_case_weld_preload_modes(const io::SiCase&, const CaseBeamWeldPreload&,
                              std::span<const core::EvaluationTarget>, CaseBeamMassGenerations,
                              const numerics::eigen::GeneralizedRequest&,
                              const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                              std::uint64_t interval_steps, core::ResourcePlan&) noexcept;

/// All six free components per member, without assuming decoupled motion.
/// The context names the first trial; targets bind all members in Case order.
/// Every member must share the physical model, matrix generation and time zero.
[[nodiscard]] core::Result<CaseBeamWeldSpectrum> solve_case_weld_rest_modes(
    const io::SiCase&, std::span<const CaseBeamWeldMember>, std::span<const core::EvaluationTarget>,
    CaseBeamMassGenerations, const numerics::eigen::GeneralizedRequest&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, std::uint64_t interval_steps, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

/// Solve K phi = lambda M phi for the complete free subspace of an accepted rest beam.
/// Only exact fixed Cartesian supports and retained TwoWord output are admitted here.
[[nodiscard]] core::Result<CaseBeamRestSpectrum> solve_case_beam_rest_modes(
    const io::SiCase&, const CaseBeamLoadedInitial&, const CaseBeamReference&,
    const CaseBeamConstitutiveReference&, CaseBeamMassGenerations,
    const numerics::eigen::GeneralizedRequest&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&, std::uint64_t interval_steps,
    CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
