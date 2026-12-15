#pragma once

#include "case_beam_loaded_startup.hpp"
#include "case_beam_weld.hpp"

#include <uvlas/numerics/eigen_generalized.hpp>
#include <uvlas/structure/pg_reference_geometry.hpp>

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

/// The fixed chart, reference frame, elasticity, density and viscosity.
struct PgBeamShellIdentity {
    std::array<std::byte, 32> bytes{};
    bool operator==(const PgBeamShellIdentity&) const = default;
};

/// Only a prepared shell can issue an identity and an optional viscous
/// operator for a particular mass, stiffness and attachment frame.
class PgBeamRestBinding {
public:
    PgBeamRestBinding() noexcept = default;
    [[nodiscard]] std::span<const BeamMassInterval> entries() const noexcept {
        return entries_;
    }
    [[nodiscard]] std::optional<PgBeamShellIdentity> identity() const noexcept {
        return identity_;
    }
    [[nodiscard]] bool matches(std::span<const BeamMassInterval> stiffness,
                               std::span<const BeamMassInterval> mass,
                               structure::detail::BeamReferenceFrame frame,
                               core::NumericalGeneration generation) const noexcept {
        return !identity_ || (stiffness_ == stiffness.data() && mass_ == mass.data() &&
                              rotation_ == frame.rotation.data() &&
                              origin_ == frame.origin_metres.data() && generation_ == generation &&
                              (entries_.empty() || entries_.size() == stiffness.size()));
    }

private:
    friend class PgBeamRestShell;
    PgBeamRestBinding(std::span<const BeamMassInterval> stiffness,
                      std::span<const BeamMassInterval> mass,
                      std::span<const BeamMassInterval> entries,
                      structure::detail::BeamReferenceFrame frame,
                      core::NumericalGeneration generation, PgBeamShellIdentity identity) noexcept
        : stiffness_(stiffness.data()),
          mass_(mass.data()),
          rotation_(frame.rotation.data()),
          origin_(frame.origin_metres.data()),
          generation_(generation),
          identity_(identity),
          entries_(entries) {}
    const BeamMassInterval *stiffness_{}, *mass_{};
    const structure::ExactRational *rotation_{}, *origin_{};
    std::optional<core::NumericalGeneration> generation_;
    std::optional<PgBeamShellIdentity> identity_;
    std::span<const BeamMassInterval> entries_;
};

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
    PgBeamRestBinding binding{};
};

/// Rows after the free beam coordinates follow the supplied interior chart.
/// The three owned reduced operators retain the joint contributions and a
/// bound on the absolute coefficient error row sums in physical units.
/// The velocity tangent at the same equilibrium is retained independently;
/// the eigenpairs and clamp reactions still solve the undamped K/M problem.
struct PgBeamRestSpectrum : CaseBeamWeldSpectrum {
    numerics::linear::Context context;
    core::EvaluationTarget endpoint;
    numerics::PrecisionBuffer<double> stiffness, mass, damping;
    core::PlannedBuffer<double> stiffness_error, mass_error, damping_error;
    core::PlannedBuffer<CaseBeamWeldTangent> clamp_reactions;
    std::optional<PgBeamShellIdentity> shell_identity;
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
