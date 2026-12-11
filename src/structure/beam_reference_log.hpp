#pragma once

#include "beam_section.hpp"

#include <cstdint>

namespace uvlas::structure::detail {

struct BeamLogInterval {
    ExactRational lower, upper;
};

struct BeamReferenceLog {
    std::array<BeamLogInterval, 3> translation_metres, rotation_radians;
    /// Sufficient lower/upper bounds on the longitudinal tube factor.
    BeamLogInterval tube_margin;
    PgReferenceCallInfo work;
};

struct BeamLogPrecision {
    const ExactRational& maximum_translation_width_metres;
    const ExactRational& maximum_rotation_width_radians;
};

struct BeamReferenceFrame {
    const BeamMatrix3& rotation;
    const BeamVector& origin_metres;
};

enum class BeamTubeShape : std::uint8_t { BoundingEnvelope, Rectangle };

/// Proper rotations and positive length and envelope have already been qualified.
/// A rectangular material section attains the envelope bound at its corners.
[[nodiscard]] core::Result<BeamReferenceLog> qualify_beam_reference_log(
    const BeamReferenceFrame& first, const BeamReferenceFrame& last,
    const ExactRational& material_length_metres, const std::array<ExactRational, 2>& envelope_yz,
    BeamTubeShape, const BeamLogPrecision&, const PgReferenceLimits&, core::ResourcePlan&) noexcept;

struct BeamReferenceLogColumns {
    // Original endpoint world translation / right body rotation columns.
    // Row components of the logarithm are translation then rotation.
    std::array<std::array<BeamLogInterval, 6>, 12> columns;
    PgReferenceCallInfo work;
};

/// Proper rotations and the positive reference tube must be qualified by
/// the receiver before generating these principal logarithm columns.
[[nodiscard]] core::Result<BeamReferenceLogColumns>
beam_reference_log_columns(const BeamReferenceFrame& first, const BeamReferenceFrame& last,
                           const PgReferenceLimits&, core::ResourcePlan&) noexcept;

struct BeamWorldVelocity {
    const std::array<BeamLogInterval, 3>& translation;
    const std::array<BeamLogInterval, 3>& angular;
};

struct BeamPlacementLogRates {
    // Translation and rotation in the first endpoint's moving body frame.
    std::array<BeamLogInterval, 6> first_derivative, second_derivative;
    std::array<BeamLogInterval, 3> first_endpoint_body_spin;
    PgReferenceCallInfo work;
};

/// The endpoint world velocities are constant along this instantaneous path.
[[nodiscard]] core::Result<BeamPlacementLogRates>
beam_placement_log_rates(const BeamReferenceFrame&, const BeamReferenceFrame&,
                         const std::array<BeamWorldVelocity, 2>&, const PgReferenceLimits&,
                         core::ResourcePlan&) noexcept;

struct BeamRightChartJacobian {
    std::array<BeamLogInterval, 9> entries;
    PgReferenceCallInfo work;
};

/// Qualifies both rotations and the principal anchor-to-current chart.
[[nodiscard]] core::Result<BeamRightChartJacobian>
beam_right_chart_jacobian(const BeamMatrix3& anchor, const BeamReferenceFrame& current,
                          const ExactRational& material_length_metres,
                          const ExactRational& rotation_width, const PgReferenceLimits&,
                          core::ResourcePlan&) noexcept;

} // namespace uvlas::structure::detail
