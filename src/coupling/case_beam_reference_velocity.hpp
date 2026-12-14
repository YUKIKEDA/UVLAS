#pragma once

#include "case_beam_mass_action.hpp"

namespace uvlas::coupling::detail {
/// Whole-material-interval coefficients from qualified Case beam endpoints.
/// Columns use world translation and rotation about the current body axes.
class CaseBeamReferenceVelocity {
public:
    CaseBeamReferenceVelocity(CaseBeamReferenceVelocity&&) noexcept = default;
    CaseBeamReferenceVelocity& operator=(CaseBeamReferenceVelocity&&) noexcept = default;
    [[nodiscard]] core::Result<CaseBeamVelocityColumns> view() const& noexcept;
    [[nodiscard]] core::Result<CaseBeamVelocityColumns> view() const&& = delete;
    [[nodiscard]] core::Result<CaseBeamMaterialMotion> material_motion() const& noexcept;
    [[nodiscard]] core::Result<CaseBeamMaterialMotion> material_motion() const&& = delete;
    [[nodiscard]] std::uint64_t scalar_work() const noexcept {
        return scalar_work_;
    }

private:
    friend core::Result<CaseBeamReferenceVelocity> prepare_case_beam_placement_velocity(
        const CaseBeamReferenceData&, const std::array<CaseBeamReferenceEndpoint, 2>&,
        const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
        const CaseBeamMassLimits&, core::ResourcePlan&,
        const std::array<structure::detail::BeamWorldVelocity, 2>*) noexcept;
    explicit CaseBeamReferenceVelocity(
        core::PlannedBuffer<BeamMassInterval>&& coefficients) noexcept
        : coefficients_(std::move(coefficients)) {}
    core::PlannedBuffer<BeamMassInterval> coefficients_;
    std::array<std::array<aero::detail::p1::Bound, 6>, 12> tails_{};
    std::array<std::array<aero::detail::p1::Bound, 6>, 2> motion_tails_{};
    std::uint64_t scalar_work_{};
};

[[nodiscard]] core::Result<CaseBeamReferenceVelocity> prepare_case_beam_placement_velocity(
    const CaseBeamReferenceData&, const std::array<CaseBeamReferenceEndpoint, 2>&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, core::ResourcePlan&,
    const std::array<structure::detail::BeamWorldVelocity, 2>* = nullptr) noexcept;

} // namespace uvlas::coupling::detail
