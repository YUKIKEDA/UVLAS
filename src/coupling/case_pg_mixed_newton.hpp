#pragma once

#include "case_pg_flat_aero_balance.hpp"
#include "fixed_bdf2_circulation.hpp"
#include "wake_strength_transition.hpp"

#include <array>
#include <functional>
#include <uvlas/numerics/dense_solve.hpp>
#include <variant>

namespace uvlas::coupling::detail {

/// Fixed-history BDF2 step. The parent and older circulation solves must be
/// those of the same accepted endpoints as the material and structural samples.
struct PgMixedEarlier {
    const WakeMaterialTransition& previous_transition;
    const WakeMaterialSnapshot& older;
    const DiscreteKnownCirculation& older_circulation;
    /// If supplied by a solved endpoint, these two samples must match
    /// the structural stencil. A predictor alone cannot supply them.
    std::optional<std::array<PgFlatMotionSample, 2>> motion{};
};
class CasePgBareJ1State;

struct PgMixedHistory {
    FreeWakeTrialEndpoint parent;
    const DiscreteKnownLoads& parent_loads;
    std::variant<PgMixedEarlier, std::reference_wrapper<const CasePgBareJ1State>> earlier;
    std::span<const DiscreteWakePanel> panels;
};

struct PgMixedStage {
    const io::SiCase& source;
    const PgAeroMap& map;
    const CaseMixedAeroAssembly& predictor;
    std::span<const PgPrescribedAeroStage> prescribed;
    aero::detail::P1ActionStamp stamp;
    const PgMixedHistory& history;
    const DiscreteVectorLoadInput& load;
    const DiscreteCirculationRequest& circulation;
    const FreeWakeTrialLimits& transport;
    const PgAeroLimits& aero;
};

struct PgMixedWorkspace {
    aero::detail::pchip::CurveWorkspace& curves;
    core::Workspace& kinematics;
    aero::detail::GeometryWorkspace& coordinates;
    aero::detail::GlobalWorkspace& global;
    aero::detail::SharedP1Workspace& shared;
    aero::detail::LocalPacketWorkspace& local;
    aero::detail::P1Workspace& kernel;
    core::Workspace& structure;
};

/// The initial shell state and acceleration come exclusively from the solved
/// history. The trial predictor does not supply either history column.
struct PgMixedFirstStructure {
    const CasePgChart& owner;
    const CasePgFlatTrialPatch& patch;
    structure::PgSparseChartInput predictor;
};

struct PgMixedStructure {
    const CasePgChart& owner;
    const CasePgFlatTrialPatch& patch;
    PgFlatMotionSample previous, older;
    const structure::ExactRational& seconds;
    structure::PgSparseChartInput predictor;
};

struct PgMixedLimits {
    PgFlatStructuralLimits structure;
    structure::PgReferenceLimits projection;
    numerics::linear::Limits linear;
    numerics::linear::Accuracy accuracy{numerics::linear::Norm::Infinity,
                                        0.,
                                        0.,
                                        0.,
                                        core::ObservationId{0},
                                        core::ObservationId{0}};
    const numerics::linear::ConsumerEvaluator<double>& evaluator;
    std::uint64_t maximum_iterations{}, maximum_actions{};
    double force_newtons{}, velocity_metres_per_second{}, position_metres{},
        circulation_metres_squared_per_second{};
};

struct PgMixedIteration {
    double momentum{}, transport{}, normal_velocity{}, displacement{}, circulation_change{};
    double speed_change{}, linear_force{}, linear_transport{};
};

/// A view of the solved endpoint and the history needed by the following step.
/// Keep the solution, its previous endpoint and the known-flow provider alive.
/// Only the panels of the *new* configuration are supplied by the caller.
struct PgMixedFollowing {
    PgFlatMotionSample motion, previous;
    DiscreteNonpenetrationInput boundary;
    DiscreteKnownFlowInput ambient;
    WakeMaterialSnapshot current, older;
    const WakeMaterialTransition& transition;
    const DiscreteKnownLoads& loads;
    const DiscreteKnownCirculation& previous_circulation;
    DiscreteLoadVector force_newtons, moment_newton_metres, origin_metres;

    [[nodiscard]] PgMixedHistory
    history(std::span<const DiscreteWakePanel> next_panels) const& noexcept {
        return {
            {{boundary, current.points}, ambient, {}},
            loads,
            PgMixedEarlier{transition, older, previous_circulation, std::array{motion, previous}},
            next_panels};
    }
    [[nodiscard]] PgMixedHistory history(std::span<const DiscreteWakePanel>) const&& = delete;
};

struct PgMixedSavedEndpoint {
    structure::PgSparseChartIdentity chart{};
    aero::detail::P1ActionStamp previous_stamp{};
    core::AcceptedStateId parent{0};
    structure::ExactRational seconds{}, previous_seconds{};
    core::PlannedBuffer<structure::PgCartesianExactPosition> previous_position, previous_velocity;
    core::PlannedBuffer<std::byte> row_storage, panel_storage, point_storage, older_storage;
    std::span<const DiscreteCollocation> rows;
    std::span<const DiscreteWakePanel> panels;
    std::span<const WakeMaterialPoint> points, older;
};

/// A converged trial, not a commit of the caller's histories.
struct PgMixedResult {
    core::PlannedBuffer<structure::PgCartesianExactPosition> position, velocity;
    /// SI coordinates in release order, then force residuals in chart order.
    /// The force row is the projected physical equation, before Schur elimination.
    core::PlannedBuffer<double> wake_positions, momentum_newtons;
    PgAeroTrial stage;
    DiscreteKnownLoads loads;
    FreeWakeTrial transport;
    core::PlannedBuffer<PgMixedIteration> history;
    std::size_t evaluations{};
    std::uint64_t actions{};
    PgMixedSavedEndpoint saved;

    /// Rebind after moving the result. The caller ratifies the trial before
    /// using this view to advance the material history.
    [[nodiscard]] core::Result<PgMixedFollowing> following(const PgMixedHistory&,
                                                           std::uint64_t maximum_steps,
                                                           core::ResourcePlan&) const& noexcept;
    [[nodiscard]] core::Result<PgMixedFollowing> following(const PgMixedHistory&, std::uint64_t,
                                                           core::ResourcePlan&) const&& = delete;
};

/// A predictor has no accepted history. Its wake residual and loads are
/// evaluated at the caller's new positions with the exact BDF2 velocity.
struct PgMixedPrediction {
    PgAeroTrial stage;
    DiscreteKnownLoads loads;
    FreeWakeTrial transport;
};
[[nodiscard]] core::Result<PgMixedPrediction>
predict_pg_mixed_step(const PgMixedStructure&, const PgMixedStage&, const PgMixedLimits&,
                      PgMixedWorkspace&, core::ResourcePlan&) noexcept;

/// One fixed flat shell, one material surface and prescribed neighbours.
/// Solve for all free structural and particle coordinates. Circulation is
/// eliminated by the actual known-flow solve at each residual and variation.
[[nodiscard]] core::Result<PgMixedResult>
solve_pg_mixed_newton(const PgMixedStructure&, const PgMixedStage&, const PgMixedLimits&,
                      PgMixedWorkspace&, core::ResourcePlan&) noexcept;

/// Use the qualified bare solution to build temporary Taylor values for
/// structural BDF2. Every free wake particle uses its real birth location.
[[nodiscard]] core::Result<PgMixedResult>
solve_pg_mixed_first(const PgMixedFirstStructure&, const PgMixedStage&, const PgMixedLimits&,
                     PgMixedWorkspace&, core::ResourcePlan&) noexcept;
} // namespace uvlas::coupling::detail
