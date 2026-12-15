#pragma once

#include "case_beam_reference.hpp"
#include "case_flow_clock.hpp"

#include <span>
#include <uvlas/core/state.hpp>

namespace uvlas::coupling::detail {

using CaseBeamPhysicalInterval = structure::detail::BeamLogInterval;

/// A physical step can cross an interval only for a declared chart change
/// at the same step size. A null grid admits only same-interval steps.
[[nodiscard]] bool case_beam_consecutive(const case_clock_detail::Grid*,
                                         const CaseFlowClockQuery& previous,
                                         const CaseFlowClockQuery& next) noexcept;

struct CaseBeamWorldVelocity {
    std::array<CaseBeamPhysicalInterval, 3> translation_metres_per_second;
    std::array<CaseBeamPhysicalInterval, 3> spatial_rotation_radians_per_second;
};

struct CaseBeamBdf2Generations {
    core::GeometryGeneration reference;
    core::PrecisionGeneration precision;
    bool operator==(const CaseBeamBdf2Generations&) const = default;
};

/// The time-step owner supplies the projection of the actual canonical state
/// payload. Angular rates use the same fixed Case axes at all three nodes.
struct CaseBeamProjectedWorldVelocity {
    io::SchemaIdentity source;
    std::uint64_t beam;
    structure::detail::BeamSectionSymmetry symmetry;
    CaseBeamBdf2Generations generations;
    core::ModelFingerprint model;
    core::ModelGeneration model_generation;
    core::NumericalGeneration numerical_generation;
    core::StateFingerprint state_payload;
    CaseFlowClockQuery time;
    std::array<CaseBeamWorldVelocity, 2> ends;
};

/// Match one physical velocity projection to its model and retained payload.
[[nodiscard]] bool
case_beam_velocity_matches(const CaseBeamReferenceData&, const CaseBeamProjectedWorldVelocity&,
                           CaseBeamBdf2Generations, const core::EvaluationTarget&,
                           core::NumericalGeneration, core::StateFingerprint) noexcept;

/// The accepted values already checked by the step owner. This boundary
/// checks the supplied ancestry against the trial's actual parent target.
struct CaseBeamAcceptedWorldVelocity {
    core::ParentIdentity accepted;
    std::optional<core::ParentIdentity> predecessor;
    std::reference_wrapper<const CaseBeamProjectedWorldVelocity> projection;
};

struct CaseBeamWorldAcceleration {
    std::array<CaseBeamPhysicalInterval, 3> translation_metres_per_second_squared;
    std::array<CaseBeamPhysicalInterval, 3> spatial_rotation_radians_per_second_squared;
};

struct CaseBeamBdf2Acceleration {
    core::EvaluationTarget target;
    std::array<CaseBeamWorldAcceleration, 2> ends;
    structure::PgReferenceCallInfo work;
};

/// Evaluate D_h of the physical velocity on one Case interval. History runs
/// from the committed parent to its predecessor, as supplied by the step owner.
/// The caller owns state decoding, reference Log and pose/chart qualification. This call
/// preserves those states and the trial and returns the bound original target.
[[nodiscard]] core::Result<CaseBeamBdf2Acceleration>
evaluate_case_beam_bdf2(const CaseBeamReference&, const case_clock_detail::Grid&,
                        const core::TrialState&, const CaseBeamProjectedWorldVelocity& current,
                        std::span<const CaseBeamAcceptedWorldVelocity> history,
                        CaseBeamBdf2Generations, const CaseFlowClockLimits&,
                        const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
