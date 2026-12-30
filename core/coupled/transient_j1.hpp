#pragma once
#include "aero/wake_history.hpp"
#include "coupled/pg_motion.hpp"
#include "structure/pg_dynamics.hpp"
#include "structure/pg_history.hpp"

namespace uvlas::coupled::j1 {
struct TransientModel {
    structure::shell::DynamicPlate plate;
    PlateGrid grid; // key.trial identifies the initial frame
    aero::detail::GrowthModel growth;
    double air_density;
};
struct ForceCaps {
    structure::Rational original, reduced; // absolute half widths in N
};
struct TransientLimits {
    structure::shell::PlateLimits plate;
    MappingLimits mapping;
    aero::detail::UnsteadyLimits flow;
    double tangent_residual_scale;
    ForceCaps value, derivative;
    // Optional bounded 256-bit projection of the same continuous PG moments.
    std::optional<structure::PgTraceLimits> projection{};
};
struct InitialFrame {
    structure::shell::PlateEndpoint structure; // total force at t=0
    structure::PgChartInput acceleration;
    std::span<const aero::detail::BoundStrength> circulation;
    std::span<const aero::detail::InitialRate> rates;
    aero::Position wind;
};
class TransientParent final {
public:
    using Owner = std::shared_ptr<const TransientParent>;
    [[nodiscard]] bool matches_model(const TransientModel&) const noexcept;
    TransientParent(const TransientParent&) = delete;
    TransientParent& operator=(const TransientParent&) = delete;
    const PlateGrid& grid() const& noexcept {
        return grid_;
    }
    const aero::detail::WakeGrowth::Owner& wake() const& noexcept {
        return wake_;
    }
    const structure::shell::PlateHistory& current() const& noexcept {
        return current_;
    }
    const structure::shell::PlateHistory& earlier() const& noexcept {
        return earlier_;
    }
    const PlateGrid& grid() const&& = delete;
    const aero::detail::WakeGrowth::Owner& wake() const&& = delete;
    const structure::shell::PlateHistory& current() const&& = delete;
    const structure::shell::PlateHistory& earlier() const&& = delete;
    std::span<const aero::detail::InitialRate> initial() const&& = delete;
    std::span<const aero::detail::InitialRate> initial() const& noexcept {
        return initial_;
    }

private:
    friend struct FrameBuilder;
    TransientParent() = default;
    // A trial must name its actual predecessor when sealed. Do not
    // retain an unbounded chain of prior frames for this check.
    std::weak_ptr<const TransientParent> source_;
    PlateGrid grid_{};
    aero::detail::WakeGrowth::Owner wake_;
    structure::shell::PlateHistory current_{}, earlier_{};
    std::vector<aero::detail::InitialRate> initial_;
    structure::shell::Isotropic material_{};
    structure::Rational density_{};
    double air_density_{};
};
// The coupled initialization must supply the consistent initial total
// load, acceleration, circulation and rate. This constructs the empty
// material-wake stencil and verifies its structural balance.
[[nodiscard]] numeric::Result<TransientParent::Owner>
start_transient(const TransientModel&, InitialFrame, const TransientLimits&,
                const std::stop_token& stop = {}) noexcept;
struct TransientInput {
    TransientParent::Owner parent;
    transfer::Key key;                         // same trial for the endpoint and its direction
    structure::Rational time;                  // (parent epoch + 1) * exact two-word step
    structure::shell::PlateEndpoint structure; // load excludes aerodynamics
    std::span<const aero::detail::MaterialPosition> positions;
    aero::Position wind, origin;
};
struct TransientDirection {
    TransientParent::Owner parent;
    transfer::Key key;
    structure::shell::PlateEndpoint structure; // delta r, delta u, delta external load
    std::span<const aero::detail::MaterialPosition> positions;
    aero::Position wind, origin;
};
struct TransientAction {
    TransientParent::Owner parent, candidate;
    structure::shell::DynamicPair structure;
    aero::detail::UnsteadyTangent flow;
    MovingForces aerodynamic;
    structure::PgValues reduced_width, derivative_width;
    transfer::Widths mapping_error, direction_error;
};
// Reuse is confined to one parent and trial. The plate also compares
// its complete BDF2 inputs, including the assembled aerodynamic load.
namespace step_detail {
struct MappedHistory;
}
class TransientPoint final {
    TransientParent::Owner parent_;
    transfer::Key key_{};
    structure::shell::Bdf2Point plate_;
    aero::detail::FixedTangentPoint flow_;
    friend numeric::Result<TransientAction>
    transient_action(const TransientModel&, const TransientInput&, const TransientDirection&,
                     const TransientLimits&, const std::stop_token&, TransientPoint*,
                     const step_detail::MappedHistory*, std::optional<aero::detail::FixedAge>,
                     std::optional<std::span<const aero::detail::CirculationVariation>>) noexcept;
};
// Fixed history. Circulation is implicitly eliminated unless the original
// system is requested with all circulation directions supplied. Always retain the
// original rows and material transport residuals. Candidate is a trial
// stencil only: the outer solver owns acceptance, output and commit.
[[nodiscard]] numeric::Result<TransientAction> transient_action(
    const TransientModel&, const TransientInput&, const TransientDirection&, const TransientLimits&,
    const std::stop_token& stop = {}, TransientPoint* point = nullptr,
    const step_detail::MappedHistory* history = nullptr,
    std::optional<aero::detail::FixedAge> window = {},
    std::optional<std::span<const aero::detail::CirculationVariation>> original = {}) noexcept;

// Internal continuation after at least one interval. The caller still
// owns nonlinear acceptance and whole-Case checkpoint compatibility.
struct ParentHistory {
    structure::shell::PlateBytes plate;
    aero::detail::WakeBytes wake;
    structure::PgTraceId digest{};
};
struct ParentHistoryLimits {
    structure::shell::HistoryLimits plate;
    std::uint64_t wake_bytes;
};
[[nodiscard]] numeric::Result<ParentHistory>
save_transient_parent(const TransientModel&, const TransientAction&, const TransientLimits&,
                      ParentHistoryLimits, const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<TransientParent::Owner>
restore_transient_parent(const TransientModel&, transfer::Key, aero::ReleaseEpoch,
                         const ParentHistory&, const TransientLimits&, ParentHistoryLimits,
                         const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
