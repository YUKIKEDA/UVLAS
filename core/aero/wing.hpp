#pragma once
#include "aero/kinematics.hpp"
#include "aero/packet.hpp"
#include "aero/steady.hpp"

namespace uvlas::aero::detail {
// Prepared by the same physical map as the vortex nodes, at (3/4,1/2)
// in each physical cell. No inference from the dual vortex lattice.
struct Station {
    FaceId face;
    Position location, chord_tangent, span_tangent, surface_velocity;
};
struct WingInput {
    Contact::Owner geometry;
    Kinematics::Owner mapping;
    std::span<const Station> stations;
    SteadyWakeClosure closure;
    Position wind, origin;
    numeric::WordPair radius;
    double density;
};
// Incremental to already owned Contact and Kinematics. Byte counts are
// estimates for this solver only, query_steps counts lookups and BVH
// visits, edge_actions counts kernels, dense_work charges 4 n^3 units.
struct WingCost {
    std::uint64_t workspace_bytes, output_bytes, queries, query_steps, edge_actions, dense_work;
};
struct WingLimits {
    WingCost capacity;
    Admission admission;
    double matrix_absolute, velocity_scale, load_width;
};
struct WingRow {
    Station station;
    double circulation;
    P1Enclosure residual;
};
struct VertexLoad {
    PointId point;
    EnclosedVector force;
};
struct GeneralizedLoad {
    DofId coordinate;
    P1Enclosure force;
};
struct WingSolution {
    Contact::Owner geometry;
    Kinematics::Owner mapping;
    Position wind, origin;
    numeric::WordPair radius;
    double density;
    std::vector<WingRow> rows;
    std::vector<EdgeLoad> edges;
    std::vector<VertexLoad> vertices;
    std::vector<GeneralizedLoad> generalized;
    EnclosedVector force, moment;
    P1Enclosure power, explicit_power;
    // Query, lookup and kernel counts are observed. Storage and dense
    // work retain the admitted forecast, not a process measurement.
    WingCost usage;
};
// Re-evaluate the prescribed, stripwise constant W-P1 sheet at fixed face
// circulations. The caller qualifies these residuals against its SI scale.
struct RetainedRows {
    std::vector<WingRow> rows;
    WingCost usage;
};
[[nodiscard]] numeric::Result<RetainedRows> retained_residual(const WingInput&,
                                                              std::span<const WingRow>, WingLimits,
                                                              std::stop_token = {}) noexcept;
// Circulatory loads only, evaluated on the current map with the inherited
// face strengths. Neither a circulation solve nor an SI compatibility gate.
// The caller checks the returned rows and supplies H GammaDot separately.
[[nodiscard]] numeric::Result<WingCost> plan_retained_loads(const WingInput&) noexcept;
[[nodiscard]] numeric::Result<WingSolution> retained_loads(const WingInput&,
                                                           std::span<const WingRow>, WingLimits,
                                                           std::stop_token = {}) noexcept;
[[nodiscard]] numeric::Result<WingCost> plan_wing(const WingInput&) noexcept;
[[nodiscard]] numeric::Result<WingSolution> solve_wing(const WingInput&, WingLimits,
                                                       std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
