#pragma once
#include "aero/wing.hpp"

namespace uvlas::aero::detail {
struct StaticReplay;
struct PointVariation {
    PointId point;
    Position location, velocity;
};
struct CirculationVariation {
    FaceId face;
    numeric::WordPair delta;
};
struct EliminateCirculation {};
using CirculationMode = std::variant<EliminateCirculation, std::span<const CirculationVariation>>;
struct WingDirection {
    Contact::Owner geometry;
    Kinematics::Owner mapping;
    std::span<const PointVariation> points; // all canonical points, including the wake
    std::span<const Station> stations;      // variations, one per bound panel
    Position wind, origin;
    numeric::WordPair radius, density;
    CirculationMode circulation;
};
struct WingTangentLimits {
    WingLimits steady;
    ScatterAccuracy induction; // optional budget covers all P1 evaluations
    double residual_scale, output_width;
};
struct WingRowVariation {
    FaceId face;
    numeric::WordPair circulation;
    P1Enclosure residual;
    EnclosedVector normal;
};
struct EdgeVariation {
    EdgeId edge;
    EnclosedVector midpoint, velocity, induced, force;
};
struct WingTangent {
    WingSolution value;
    std::vector<WingRowVariation> rows;
    std::vector<EdgeVariation> edges;
    std::vector<VertexLoad> vertices;
    // J^T delta f at fixed linear vertex map. Nonlinear delta J^T f
    // belongs to the caller supplying a nonlinear attachment.
    std::vector<GeneralizedLoad> generalized;
    EnclosedVector force, moment;
    P1Enclosure power;
    P1Usage induction;
};
[[nodiscard]] numeric::Result<P1Cost> plan_wing_induction(const WingInput&,
                                                          const WingDirection&) noexcept;
[[nodiscard]] numeric::Result<WingTangent> linearize_wing(const WingInput&, const WingDirection&,
                                                          WingTangentLimits, std::stop_token = {},
                                                          const StaticReplay* = nullptr) noexcept;
} // namespace uvlas::aero::detail
