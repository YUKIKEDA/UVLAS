#pragma once
#include "aero/wake.hpp"
#include "aero/wing.hpp"

namespace uvlas::aero::detail {
struct InitialRate {
    FaceId face;
    numeric::WordPair rate;
};
struct UnsteadyInput {
    WakeGrowth::Owner parent;
    Contact::Owner bound;
    Kinematics::Owner mapping;
    std::span<const Station> stations;
    std::span<const MaterialPosition> positions;
    // Required only for the first interval, from consistent initialization.
    std::span<const InitialRate> initial;
    ReleaseEpoch epoch;
    numeric::ModelId model;
    std::uint64_t input_revision;
    Position wind, origin;
    double density;
    std::optional<FixedAge> window{};
};
struct UnsteadyLimits {
    GrowthLimits growth;
    std::uint64_t max_panels, probe_steps;
    double matrix_absolute, velocity_scale, output_width;
    // Explicit per-owner reservation for a fixed-window extraction.
    // Zero disables replay, absence keeps the local sequential bound.
    std::optional<std::uint64_t> fixed_replay_bytes{};
};
struct EndpointRow {
    WingRow equation;
    P1Enclosure rate;
};
struct CirculatoryLoad {
    EdgeLoad load;
    EnclosedVector location;
};
struct NoncirculatoryLoad {
    FaceId face;
    FacetId facet;
    EnclosedVector location, area, force;
};
struct UnsteadySolution {
    WakeGrowth::Owner parent, candidate;
    Kinematics::Owner mapping;
    Position wind, origin;
    double density;
    std::vector<InitialRate> initial;
    std::vector<EndpointRow> rows;
    std::vector<CirculatoryLoad> edges;
    std::vector<NoncirculatoryLoad> triangles;
    std::vector<VertexLoad> vertices;
    std::vector<GeneralizedLoad> generalized;
    EnclosedVector force, moment;
    P1Enclosure power, explicit_power;
    P1Usage usage;
};
// Condense circulation at the supplied trial positions. Transport and
// mechanical residuals remain with the simultaneous nonlinear solver.
[[nodiscard]] numeric::Result<UnsteadySolution> solve_unsteady(const UnsteadyInput&, UnsteadyLimits,
                                                               std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
