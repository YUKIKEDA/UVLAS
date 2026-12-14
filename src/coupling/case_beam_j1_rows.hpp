#pragma once

#include "case_beam_inertia_newton.hpp"
#include "j1_initial_system.hpp"

namespace uvlas::coupling::detail {

/// Explicit solve scales in original order. Constraint residuals are rates
/// squared (s^-2) of the dimensionless original constraint, and the
/// corresponding multiplier has work units.
struct CaseBeamJ1Scales {
    std::span<const BeamMassInterval> acceleration, force, constraint_acceleration;
    std::span<const BeamMassInterval> original_constraint; ///< Metres or radians, by row.
    BeamMassInterval multiplier_work;
};

struct CaseBeamJ1SupportSite {
    std::uint64_t id{};
    std::uint8_t endpoint{}, component{};
    bool operator==(const CaseBeamJ1SupportSite&) const = default;
};

/// Owns a single beam's dense J1 structural data in endpoint order, including
/// all original constraints before any global layout assembly.
class CaseBeamJ1Rows {
public:
    /// Diagnostic view. Its circulation-dependent fields are empty.
    [[nodiscard]] J1InitialRows structure() const& noexcept;
    [[nodiscard]] J1InitialRows structure() const&& = delete;
    [[nodiscard]] const std::optional<CaseBeamInitialStateResidual>&
    initial_support() const& noexcept {
        return qualified_state_;
    }
    [[nodiscard]] const auto& initial_support() const&& = delete;
    [[nodiscard]] CaseBeamJ1Scales scales() const& noexcept;
    [[nodiscard]] CaseBeamJ1Scales scales() const&& = delete;
    [[nodiscard]] std::uint64_t beam() const noexcept {
        return beam_;
    }
    [[nodiscard]] std::span<const CaseBeamJ1SupportSite> support_sites() const& noexcept {
        return std::span{support_sites_}.first(rhs_.size());
    }
    [[nodiscard]] auto support_sites() const&& = delete;

    /// Bind into the caller's single-beam acceleration layout. The aerodynamic
    /// owner supplies the identity of its rows, and the beam checks that identity
    /// against its qualified initial state before inserting the structural rows.
    [[nodiscard]] core::Result<J1InitialRows> bind(J1InitialRows, const io::SchemaIdentity&,
                                                   const core::EvaluationTarget&,
                                                   const CaseFlowClockQuery&) const& noexcept;
    [[nodiscard]] core::Result<J1InitialRows> bind(J1InitialRows, const io::SchemaIdentity&,
                                                   const core::EvaluationTarget&,
                                                   const CaseFlowClockQuery&) const&& = delete;

private:
    friend core::Result<CaseBeamJ1Rows> project_case_beam_j1_rows(const CaseBeamInitialBlock&,
                                                                  const CaseBeamMassLimits&,
                                                                  core::ResourcePlan&) noexcept;

    using Enclosures = core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>;
    CaseBeamJ1Rows(const CaseBeamInitialStructureResult&, Enclosures&& mass,
                   Enclosures&& constraint, Enclosures&& force, Enclosures&& rhs,
                   core::PlannedBuffer<std::size_t>&& independent,
                   const std::array<BeamMassInterval, 12>& acceleration_scales,
                   const std::array<BeamMassInterval, 12>& force_scales,
                   core::PlannedBuffer<BeamMassInterval>&& constraint_scales,
                   core::PlannedBuffer<BeamMassInterval>&& original_constraint_scales,
                   const BeamMassInterval& multiplier_work) noexcept;

    io::SchemaIdentity source_;
    core::EvaluationTarget target_;
    CaseFlowClockQuery clock_;
    std::uint64_t beam_;
    std::array<CaseBeamJ1SupportSite, 12> support_sites_{};
    std::optional<CaseBeamInitialStateResidual> qualified_state_;
    Enclosures mass_, constraint_, force_, rhs_;
    core::PlannedBuffer<std::size_t> independent_;
    std::array<BeamMassInterval, 12> acceleration_scales_, force_scales_;
    core::PlannedBuffer<BeamMassInterval> constraint_scales_, original_constraint_scales_;
    BeamMassInterval multiplier_work_;
};

/// Pack M and -R0 in SI and G/c, b_c/c in original constraint-row order.
/// Enclosures retain projection error for the original residual check.
[[nodiscard]] core::Result<CaseBeamJ1Rows> project_case_beam_j1_rows(const CaseBeamInitialBlock&,
                                                                     const CaseBeamMassLimits&,
                                                                     core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
