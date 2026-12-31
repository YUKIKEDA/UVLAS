#pragma once
#include "aero/unsteady.hpp"
#include "aero/wing_tangent.hpp"

namespace uvlas::aero::detail {
struct BoundMotion {
    PointId point;
    Position location, explicit_rate;
};
struct DofMotion {
    DofId id;
    numeric::WordPair velocity;
};
// Sparse delta J, including entries which are zero in the base map.
// One row per canonical point and spatial axis, omitted entries are zero.
struct MapVariation {
    PointId point;
    std::uint8_t axis;
    DofId dof;
    numeric::WordPair coefficient;
};
struct PastMotion {
    Material id;
    Position position, previous; // X^n and X^(n-1) of this same point
};
struct BandVariation {
    EdgeId trailing;
    ReleaseEpoch epoch;
    numeric::WordPair mu;
};
// One physical direction at the stored epoch, with fixed wind and core radius.
struct NormalDirection {
    std::span<const Motion> bound;
    std::span<const MaterialPosition> material;
    std::span<const BandVariation> released; // exclude the attached row, dmu = T dGamma
    std::span<const CirculationVariation> circulation;
    std::span<const Station> stations;
};
struct NormalTangent {
    std::vector<WingRowVariation> rows; // input station order, local widths only
    P1Usage usage;
};
// Evaluate the original normal-velocity equations without solving for dGamma.
// The caller propagates PG mapping uncertainty separately.
[[nodiscard]] numeric::Result<NormalTangent> normal_tangent(const WakeGrowth::Owner&, Position wind,
                                                            std::span<const Station>,
                                                            const NormalDirection&, UnsteadyLimits,
                                                            std::stop_token = {}) noexcept;
struct FixedHistory {};
struct HistoryVariation {
    std::span<const Motion> bound;
    std::span<const PastMotion> material;
    std::span<const BandVariation> released; // attached dmu comes from T dGamma
    std::span<const CirculationVariation> circulation, prior;
    Position wind;
};
struct UnsteadyDirection {
    WakeGrowth::Owner parent;
    Kinematics::Owner mapping;
    std::variant<FixedHistory, HistoryVariation> history;
    std::span<const BoundMotion> bound;
    std::span<const DofMotion> dofs;
    std::span<const MapVariation> jacobian;
    std::span<const Station> stations;
    std::span<const MaterialPosition> positions;
    std::span<const InitialRate> initial;
    Position wind, origin;
    numeric::WordPair radius, density;
    CirculationMode circulation;
};
struct RowVariation {
    WingRowVariation equation;
    P1Enclosure rate;
};
struct TransportVariation {
    Material id;
    EnclosedVector velocity, residual;
};
struct FrontVariation {
    Attached id;
    EnclosedVector velocity;
};
struct UnsteadyTangent {
    UnsteadySolution value; // usage includes the whole tangent action
    std::vector<RowVariation> rows;
    std::vector<BandVariation> bands;
    std::vector<TransportVariation> transport;
    std::vector<FrontVariation> front;
    std::vector<EdgeVariation> edges;
    std::vector<NoncirculatoryLoad> triangles;
    std::vector<VertexLoad> vertices;
    std::vector<GeneralizedLoad> generalized;
    EnclosedVector force, moment;
    P1Enclosure power, explicit_power;
};
// Immutable fixed-window endpoint, with the circulation factor only for
// implicit directions. Caller owns each handle and serializes its publication.
class FixedTangentPoint final {
    struct State;
    std::shared_ptr<const State> state_;
    friend numeric::Result<UnsteadyTangent>
    linearize_unsteady(const UnsteadyInput&, const UnsteadyDirection&, UnsteadyLimits, double,
                       std::stop_token, FixedTangentPoint*) noexcept;
};
// A real directional derivative on the same time grid. Explicit dGamma
// gives the uncondensed residual; implicit dGamma is checked by replay.
[[nodiscard]] numeric::Result<UnsteadyTangent>
linearize_unsteady(const UnsteadyInput&, const UnsteadyDirection&, UnsteadyLimits,
                   double residual_scale, std::stop_token = {},
                   FixedTangentPoint* = nullptr) noexcept;
} // namespace uvlas::aero::detail
