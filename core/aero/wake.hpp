#pragma once

#include "aero/scatter.hpp"

#include <algorithm>
#include <optional>

namespace uvlas::aero::detail {
// The physical clock starts at t=0. An initial sheet can
// already hold material rows. Their release numbers precede the t=0
// trailing edge and do not count as accepted physical time steps.
enum class Transport { Prescribed, Free };
// Explicit closed window for a single equilibrium step. Its shifted trial
// is not a new growing-wake parent or a resumable checkpoint.
struct FixedAge {
    std::uint64_t intervals;
};
struct GrowthModel {
    numeric::ModelId id;
    std::uint64_t input_revision;
    numeric::WordPair step, radius;
    Transport transport;
};
struct BoundStrength {
    FaceId face;
    numeric::WordPair gamma;
};
struct BoundFrame {
    Contact::Owner bound;
    std::span<const BoundStrength> strengths;
    Position wind;
    ReleaseEpoch epoch;
    numeric::ModelId model;
    std::uint64_t input_revision;
};
struct MaterialPosition {
    Material id;
    Position position;
};
enum class Stencil { Birth, Bdf2, Initial, Trapezoid };
struct TransportAllowance {
    std::array<double, 3> trapezoid; // m, including new releases
    std::array<double, 3> bdf2;      // m/s
};
struct GrowthLimits {
    std::uint64_t material_points;
    ContactLimits geometry;
    ScatterAccuracy scatter;
    double velocity_width, birth_width, history_width;
    double birth_tolerance, history_tolerance;
    std::optional<TransportAllowance> transport{};
    [[nodiscard]] double tolerance(Stencil stencil, unsigned k) const {
        const bool mature = stencil == Stencil::Bdf2;
        const double cap = mature ? history_tolerance : birth_tolerance;
        if (!transport)
            return cap;
        return std::min(cap, mature ? transport->bdf2[k] : transport->trapezoid[k]);
    }
};
using TransportVector = std::array<P1Enclosure, 3>;
// A seeded IVP carries an independent constant convection velocity.
// Its initial rows have no previous position. Use the trapezoid once.
struct PrescribedSheet {
    std::uint64_t intervals;
    Position velocity;
};
struct TransportRow {
    Material id;
    PointId vertex; // snapshot-local. Material identity is independent of it.
    Position position, parent;
    std::optional<Position> previous;
    TransportVector velocity;
    Stencil stencil;
    TransportVector residual; // m for trapezoids, m/s for BDF2. None at t=0.
};
struct FrontNode {
    Attached id;
    Position position;
    TransportVector velocity;
};
struct BandValue {
    EdgeId trailing;
    ReleaseEpoch epoch;
    numeric::WordPair mu;
    SignedStrength column; // resolved at this snapshot only
};

// Immutable transport block of a simultaneous residual evaluation. Even
// a transport-converged value does not certify nonpenetration or loads.
// The coupled owner chooses which snapshot, if any, becomes the parent.
class WakeGrowth final {
public:
    using Owner = std::shared_ptr<const WakeGrowth>;
    static numeric::Result<Owner> start(GrowthModel, BoundFrame, GrowthLimits,
                                        std::stop_token = {}) noexcept;
    // Seed the steady signed TE trace at every old row, ordered by
    // release number, before the first IVP interval.
    [[nodiscard]] static numeric::Result<Owner> start_prescribed(GrowthModel, BoundFrame,
                                                                 PrescribedSheet,
                                                                 std::span<const MaterialPosition>,
                                                                 GrowthLimits,
                                                                 std::stop_token = {}) noexcept;
    // Free-sheet velocities are the field of this very bound/TE solution.
    // Do not accept precomputed or prescribed convection in their place.
    [[nodiscard]] static numeric::Result<Owner>
    start_free(GrowthModel, BoundFrame, std::uint64_t intervals, std::span<const MaterialPosition>,
               GrowthLimits, std::stop_token = {}) noexcept;
    // Synthetic, stationary BDF2 history for the fixed-window operator only.
    // The input frame is at epoch zero. The parent uses epochs 0..R by age.
    [[nodiscard]] static numeric::Result<Owner> steady_free(GrowthModel, BoundFrame, FixedAge,
                                                            std::span<const MaterialPosition>,
                                                            GrowthLimits,
                                                            std::stop_token = {}) noexcept;
    [[nodiscard]] numeric::Result<Owner> trial(BoundFrame, std::span<const MaterialPosition>,
                                               GrowthLimits, std::stop_token = {},
                                               std::optional<FixedAge> window = {}) const noexcept;
    WakeGrowth(const WakeGrowth&) = delete;
    WakeGrowth& operator=(const WakeGrowth&) = delete;
    const GrowthModel& model() const& noexcept {
        return model_;
    }
    ReleaseEpoch epoch() const noexcept {
        return epoch_;
    }
    ReleaseEpoch material_epoch() const noexcept {
        return material_epoch_;
    }
    std::uint64_t free_intervals() const noexcept {
        return free_intervals_;
    }
    const std::optional<PrescribedSheet>& prescribed_sheet() const& noexcept {
        return sheet_;
    }
    const Contact::Owner& geometry() const& noexcept {
        return geometry_;
    }
    std::span<const FrontNode> front() const& noexcept {
        return front_;
    }
    std::span<const TransportRow> rows() const& noexcept {
        return rows_;
    }
    // Includes the currently attached row, last. Ordered by (epoch, TE edge).
    std::span<const BandValue> bands() const& noexcept {
        return bands_;
    }
    std::span<const FaceTrace> traces() const& noexcept {
        return traces_;
    }
    std::span<const BoundStrength> circulation() const& noexcept {
        return gamma_;
    }
    std::span<const BoundStrength> prior_circulation() const& noexcept {
        return prior_;
    }
    std::span<const Strength> strengths() const& noexcept {
        return strengths_;
    }
    P1Usage usage() const noexcept {
        return usage_;
    }
    bool shifted_window() const noexcept {
        return shifted_;
    }
    Position wind() const noexcept {
        return wind_;
    }
    bool transport_converged() const noexcept {
        return converged_;
    }

private:
    friend struct WakeHistoryCodec;
    WakeGrowth() = default;
    // Inputs from the preceding epoch needed for transport evaluation.
    // References keep the ordinary trial path free of parent copies.
    struct Prior {
        ReleaseEpoch epoch_;
        const Contact::Owner& bound_;
        const std::vector<FrontNode>& front_;
        const std::vector<TransportRow>& rows_;
        const std::vector<BandValue>& bands_;
        const std::vector<BoundStrength>& gamma_;
        bool converged_;
    };
    static numeric::Result<Owner>
    evaluate(const Prior*, GrowthModel, BoundFrame, std::span<const MaterialPosition>, GrowthLimits,
             std::stop_token, std::optional<PrescribedSheet> = {}, std::optional<FixedAge> = {},
             std::uint64_t free_intervals = 0, bool steady = false) noexcept;
    GrowthModel model_{};
    ReleaseEpoch epoch_{}, material_epoch_{};
    std::optional<PrescribedSheet> sheet_;
    std::uint64_t free_intervals_{};
    std::vector<TransportVector> initial_velocities_; // retained, first free interval only
    Contact::Owner bound_, geometry_;
    Position wind_{};
    std::vector<FrontNode> front_;
    std::vector<TransportVector> birth_velocities_; // previous attached fluid velocities
    std::vector<TransportRow> rows_;
    std::vector<BandValue> bands_;
    std::vector<FaceTrace> traces_;
    std::vector<Strength> strengths_;
    std::vector<BoundStrength> gamma_, prior_;
    P1Usage usage_{};
    bool converged_{true};
    bool shifted_{}, steady_{};
};
} // namespace uvlas::aero::detail
