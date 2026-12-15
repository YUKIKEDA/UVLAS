#pragma once

#include "aero/p1_interval_private.hpp"
#include "case_known_flow.hpp"

namespace uvlas::coupling::detail::known_flow_detail {
struct MeteredSample {
    CaseKnownFlowJet value;
    std::uint64_t used_steps;
};

[[nodiscard]] core::Result<MeteredSample>
evaluate_metered(const CaseKnownFlowReady&, const CaseKnownFlowReady&, const CaseKnownFlowQuery&,
                 const CaseKnownFlowProjection&, aero::detail::UniformFlowWorkspace&,
                 const CaseKnownFlowLimits&, std::uint64_t maximum_steps, core::ResourcePlan&,
                 const std::stop_token&, core::FailureDetails) noexcept;

/// Fixed-time analytic continuation inputs from the same admitted Case field.
struct SpatialEnvelope {
    aero::detail::p1::Interval ambient_magnitude, sine_amplitude;
    std::array<aero::detail::p1::Interval, 3> wavevector_radians_per_metre;
};

SpatialEnvelope spatial_envelope(const CaseKnownFlowReady&, const CaseKnownFlowReady&,
                                 const CaseUniformFlowQuery&, aero::detail::UniformFlowWorkspace&,
                                 const CaseKnownFlowLimits&, core::ResourcePlan&,
                                 aero::detail::p1::Work&, core::FailureDetails);
} // namespace uvlas::coupling::detail::known_flow_detail
