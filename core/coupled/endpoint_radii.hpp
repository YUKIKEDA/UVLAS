#pragma once
#include "coupled/measured_wing.hpp"
#include "coupled/transient_newton.hpp"

namespace uvlas::coupled::j1::mapping {
struct NormalRadii {
    std::vector<Scalar> normal_speed; // PG additions only, in m/s
    std::uint64_t actions;
};
// Use the same measured wing, station order and direction as normal_tangent.
// Bound, material, released and circulation inputs use the parent's ID order.
[[nodiscard]] numeric::Result<NormalRadii>
normal_radii(const TransientModel&, const TransientParent::Owner&, const MeasuredWing&,
             const aero::detail::NormalDirection&, Limits, const std::stop_token& = {},
             const numeric::ExecutionBudget* = nullptr) noexcept;
struct EndpointRadii {
    // Absolute additions to local evaluation widths, one per vertex,
    // face and material point. Transport is in m/s for BDF2, m for birth.
    std::vector<Scalar> vertex_force, normal_speed, transport;
    std::uint64_t actions;
    Scalar moment{}; // about the same fixed origin as the unsteady load
};
// Supply the very same trial and directional inputs used in the tangent.
// Pass nullptr for fixed-history columns; otherwise supply the previous
// variation before shifting. Material directions follow transport order.
[[nodiscard]] numeric::Result<EndpointRadii>
endpoint_radii(const TransientModel&, const TransientInput&, const TransientLimits&,
               const MeasuredWing&, const aero::detail::UnsteadyTangent&,
               std::span<const aero::Position> material_direction, const StepVariation* history,
               Limits, const std::stop_token& = {},
               const numeric::ExecutionBudget* = nullptr) noexcept;
} // namespace uvlas::coupled::j1::mapping
