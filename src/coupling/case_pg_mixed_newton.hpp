#pragma once

#include "case_pg_flat_aero_balance.hpp"
#include "fixed_bdf2_circulation.hpp"
#include "wake_strength_transition.hpp"

#include <uvlas/numerics/dense_solve.hpp>

namespace uvlas::coupling::detail {

/// Fixed-history BDF2 step. The parent and older circulation solves must be
/// those of the same accepted endpoints as the material and structural samples.
struct PgMixedHistory {
    FreeWakeTrialEndpoint parent;
    const DiscreteKnownLoads& parent_loads;
    const WakeMaterialTransition& previous_transition;
    const WakeMaterialSnapshot& older;
    const DiscreteKnownCirculation& older_circulation;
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
};

/// One fixed flat shell, one material surface and prescribed neighbours.
/// Solve for all free structural and particle coordinates. Circulation is
/// eliminated by the actual known-flow solve at each residual and variation.
[[nodiscard]] core::Result<PgMixedResult>
solve_pg_mixed_newton(const PgMixedStructure&, const PgMixedStage&, const PgMixedLimits&,
                      PgMixedWorkspace&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
