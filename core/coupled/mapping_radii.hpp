#pragma once
#include "numeric/execution.hpp"
#include "structure/pg_coefficients.hpp"

#include <array>
#include <span>
#include <vector>

namespace uvlas::coupled::j1::mapping {
using Scalar = structure::Rational;
using Vector = std::array<Scalar, 3>;
// Exact sum of the packed words at equilibrium. Direction is an upper
// bound on the physical (unpacked) directional derivative norm. Both
// gaps bound Euclidean differences from PG before conversion.
struct Field {
    Vector value;
    Scalar direction, gap, direction_gap;
};
struct Station {
    Field position, velocity, chord, span;
};
struct Facet {
    bool bound;
    std::array<std::size_t, 3> ids;
};
struct Input {
    Scalar radius, density;
    Vector wind;
    // Envelopes over all signed traces including old releases. The last
    // value bounds the directional BDF2 rate of bound circulation. Its
    // equilibrium rate must be zero.
    Scalar strength, direction_strength, direction_rate;
    // One chordwise panel, one or more free age rows, all material IDs after
    // surface IDs. Use the actual facets and active load edges.
    std::span<const Field> points, surface_velocity;
    std::span<const Station> stations;
    std::span<const Facet> facets;
    std::span<const std::array<std::size_t, 2>> edges;
    bool trailing_only{}; // Parent TE probes for the birth stencil.
    bool stationary{};    // Constant wake columns; include TE and material probes.
    Scalar wind_direction{}, wind_direction_gap{}, wind_gap{};
};
struct Limits {
    std::uint64_t panels, input_bits, actions;
};
struct Radii {
    // Absolute additions from PG packing alone. Apply transpose shape
    // values in absolute value to force. Use both endpoints and h/2
    // when converting the induced speed to a birth distance.
    std::vector<Scalar> vertex_force, normal_speed, material_speed;
    std::vector<Scalar> trailing_speed; // TE probes when requested.
    std::uint64_t actions{};
    Scalar moment{}; // magnitude about world zero
};
[[nodiscard]] numeric::Result<Radii> propagate(const Input&, Limits, const std::stop_token& = {},
                                               const numeric::ExecutionBudget* = nullptr) noexcept;
} // namespace uvlas::coupled::j1::mapping
