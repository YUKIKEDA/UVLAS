#pragma once

#include "case_beam_loaded_startup.hpp"

#include <variant>

namespace uvlas::coupling::detail {

/// Force and moment row scales in original endpoint order.
[[nodiscard]] std::array<BeamMassInterval, 12>
case_beam_force_scales(const io::SiCase&, const io::schema::Case&, std::uint64_t,
                       structure::detail::ReferenceArithmetic&, aero::detail::p1::Work&);

/// Position and rotation correction scales in original endpoint order.
[[nodiscard]] std::array<BeamMassInterval, 12>
case_beam_placement_scales(const io::SiCase&, const io::schema::Case&, std::uint64_t,
                           structure::detail::ReferenceArithmetic&, aero::detail::p1::Work&);

enum class CaseBeamPointQuantity : std::uint8_t { Position, Velocity, Acceleration };

struct CaseBeamFirstPoint {
    CaseBeamFirstPoint(core::ObservationId id, CaseBeamPointQuantity kind) noexcept
        : observation(id), quantity(kind), world_components{} {}

    core::ObservationId observation;
    CaseBeamPointQuantity quantity;
    std::array<io::SiEnclosure, 3> world_components;
};

struct CaseBeamFirstNewtonResult {
    CaseBeamStepTrial candidate;
    CaseBeamInertiaNewton stage;
    CaseBeamBdf2Kinematics kinematic;
    CaseBeamStructuralAction momentum;
    std::uint64_t iterations;
    double correction_upper;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
};

/// Solve the fixed-chart first endpoint of a loaded beam with optional fixed
/// Cartesian translation rows. The true initial
/// state stays unchanged. The result retains its physical trial and original
/// residuals for the Case's endpoint recovery and observation qualification.
[[nodiscard]] core::Result<CaseBeamFirstNewtonResult> solve_case_beam_first_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    core::TrialId, core::NumericalGeneration, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest& correction,
    CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

struct CaseBeamLoadedFirst {
    CaseBeamStepState state;
    CaseBeamFirstEndpointBalance endpoint;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
    std::array<double, 4> qualification_upper;
    std::uint64_t iterations, total_iterations;
};

/// Evaluate and commit a converged first endpoint of a structural beam.
/// The Case's world centerline positions, velocities and physical accelerations are evaluated on
/// the retained candidate. Their iteration changes are checked under the declared Newton budgets.
[[nodiscard]] core::Result<CaseBeamLoadedFirst> advance_case_beam_first_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    core::TrialId, core::NumericalGeneration, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

struct CaseBeamLoadedBdf2 {
    CaseBeamStepState state;
    CaseBeamEndpointBalance endpoint;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
    std::array<double, 4> qualification_upper;
    std::uint64_t iterations;
    core::ParentIdentity start;     ///< The accepted cold start whose layout is used by the chain.
    std::uint64_t total_iterations; ///< Includes startup and all preceding Newton endpoints.
};

/// Advance the second endpoint of the same interval from both actual accepted
/// physical states. The original BDF2 kinematics and momentum are evaluated
/// before separate physical endpoint recovery and same-target qualification.
[[nodiscard]] core::Result<CaseBeamLoadedBdf2> advance_case_beam_second_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    const CaseBeamLoadedFirst&, core::TrialId, core::NumericalGeneration,
    const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
    const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

/// Continue the current constant-step interval using two consecutive accepted
/// states. Neither parent is consumed on success, cancellation, or failure.
[[nodiscard]] core::Result<CaseBeamLoadedBdf2> advance_case_beam_next_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    const CaseBeamStepState& older, const CaseBeamLoadedBdf2& previous, core::TrialId,
    core::NumericalGeneration, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

using CaseBeamLoadedStep = std::variant<CaseBeamLoadedFirst, CaseBeamLoadedBdf2>;

/// Same physical time, distinct accepted targets and recovered accelerations.
struct CaseBeamPhysicalRestart {
    CaseBeamLoadedStep left;
    CaseBeamLoadedInitial right;
};

/// A chart change keeps the last two physical states. The next chart is
/// anchored at the accepted parent, without a duplicate state at the boundary.
struct CaseBeamChartChange {
    core::ParentIdentity older, parent;
    core::ChartGeneration chart;
};

using CaseBeamLoadedBoundary = std::variant<CaseBeamPhysicalRestart, CaseBeamChartChange>;

/// Last three steps since the latest physical restart, in chronological order.
/// Each requested point is also retained once in Case declaration order.
struct CaseBeamLoadedInterval {
    core::PlannedBuffer<std::optional<CaseBeamLoadedBoundary>> boundaries;
    core::PlannedBuffer<std::optional<CaseBeamLoadedStep>> history;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
};

/// Run fixed-step intervals with declared events, step changes or chart changes.
/// Return no partial series on cancellation, missed samples, or an exhausted budget.
[[nodiscard]] core::Result<CaseBeamLoadedInterval> run_case_beam_loaded_interval(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
    const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
