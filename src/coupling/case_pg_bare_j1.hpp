#pragma once

#include "case_pg_j1_constraints.hpp"
#include "case_pg_j1_structure.hpp"
#include "pg_aero_attachment.hpp"

namespace uvlas::coupling::detail {

struct CasePgBareJ1Aero {
    const PgAeroTrial& trial;
    const DiscreteNonpenetrationInput& boundary;
    const DiscreteKnownFlowInput& flow;
    const DiscreteKnownLoads& loads;
    const MaterialWakeBirthLimits& limits;
    aero::detail::SharedP1Workspace& shared;
    aero::detail::LocalPacketWorkspace& local;
    aero::detail::P1Workspace& kernel;
};

struct CasePgBareJ1Chart {
    const CasePgChart& chart;
    const CaseStructuralSupportSample* sample{};
};

struct CasePgBareJ1MovingSupport {
    const CaseStructuralSupport& support;
    const CaseStructuralSupportSample& sample;
};

struct CasePgBareJ1Shell {
    const io::SiCase& source;
    const CasePgMaterialPatch& patch;
    const CasePgShellVolume& volume;
    const case_clock_detail::Grid& clock;
    std::variant<CasePgBareJ1Chart, CasePgBareJ1MovingSupport> support;
    const CasePgLateralTractionRule& side;
    std::optional<CasePgJ1PressureRule> pressure;
    const CasePgJ1ShellForceLimits& force_limits;
    const CasePgJ1ConstraintLimits& constraint_limits;
    aero::detail::UniformFlowWorkspace& load_curves;
};

struct CasePgBareJ1Circulation {
    aero::detail::PhysicalFaceId face{0};
    aero::detail::ScalarWords words{aero::detail::SingleWord{0}};
};

/// Owns the assembled original rows and the initial physical data they qualify.
class CasePgBareJ1System {
public:
    [[nodiscard]] structure::PgPreparedPatchIdentity patch() const noexcept {
        return aero_.patch;
    }
    [[nodiscard]] structure::PgSparseChartIdentity chart() const noexcept {
        return support_.chart();
    }
    [[nodiscard]] CaseFlowClockQuery clock() const noexcept {
        return support_.clock();
    }
    [[nodiscard]] DiscreteLoadSource origin() const noexcept {
        return aero_.bound.source;
    }
    [[nodiscard]] io::SchemaIdentity case_identity() const noexcept {
        return aero_.bound.case_identity;
    }
    [[nodiscard]] const aero::detail::PreparedTopologyOwner& topology() const& noexcept {
        return topology_;
    }
    [[nodiscard]] const aero::detail::PreparedTopologyOwner& topology() const&& = delete;
    [[nodiscard]] core::AcceptedStateId start_id() const noexcept {
        return start_id_;
    }
    [[nodiscard]] core::NumericalGeneration circulation_generation() const noexcept {
        return circulation_generation_;
    }
    [[nodiscard]] numerics::linear::Context circulation_context() const noexcept {
        return circulation_context_;
    }
    [[nodiscard]] structure::PgCartesianWords position() const& noexcept {
        return position_.view();
    }
    [[nodiscard]] structure::PgCartesianWords position() const&& = delete;
    [[nodiscard]] structure::PgCartesianWords velocity() const& noexcept {
        return velocity_.view();
    }
    [[nodiscard]] structure::PgCartesianWords velocity() const&& = delete;
    [[nodiscard]] std::span<const CasePgBareJ1Circulation> circulation() const& noexcept {
        return circulation_.values();
    }
    [[nodiscard]] std::span<const CasePgBareJ1Circulation> circulation() const&& = delete;
    [[nodiscard]] core::Result<J1InitialRows> rows() const& noexcept;
    [[nodiscard]] core::Result<J1InitialRows> rows() const&& = delete;
    [[nodiscard]] std::uint64_t force_combination_steps() const noexcept {
        return force_combination_steps_;
    }

private:
    friend core::Result<CasePgBareJ1System>
    assemble_case_pg_bare_j1(const CasePgBareJ1Aero&, const CasePgBareJ1Shell&, CasePgJ1Mass&&,
                             std::uint64_t, core::ResourcePlan&, const std::stop_token&) noexcept;

    struct CartesianWords {
        core::Precision representation;
        core::PlannedBuffer<double> high, low;
        [[nodiscard]] structure::PgCartesianWords view() const noexcept {
            return {representation, high.values(), low.values()};
        }
    };

    using Enclosures = core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>;
    CasePgBareJ1System(BareMaterialJ1Rows&& aero, CasePgJ1Constraints&& support,
                       CasePgJ1Mass&& mass, Enclosures&& force, CartesianWords&& position,
                       CartesianWords&& velocity,
                       core::PlannedBuffer<CasePgBareJ1Circulation>&& circulation,
                       aero::detail::PreparedTopologyOwner topology, core::AcceptedStateId start_id,
                       core::NumericalGeneration circulation_generation,
                       numerics::linear::Context circulation_context, std::uint64_t steps) noexcept
        : aero_(std::move(aero)),
          support_(std::move(support)),
          mass_(std::move(mass)),
          force_(std::move(force)),
          position_(std::move(position)),
          velocity_(std::move(velocity)),
          circulation_(std::move(circulation)),
          topology_(std::move(topology)),
          start_id_(start_id),
          circulation_generation_(circulation_generation),
          circulation_context_(circulation_context),
          force_combination_steps_(steps) {}

    BareMaterialJ1Rows aero_;
    CasePgJ1Constraints support_;
    CasePgJ1Mass mass_;
    Enclosures force_;
    CartesianWords position_, velocity_;
    core::PlannedBuffer<CasePgBareJ1Circulation> circulation_;
    aero::detail::PreparedTopologyOwner topology_;
    core::AcceptedStateId start_id_;
    core::NumericalGeneration circulation_generation_;
    numerics::linear::Context circulation_context_;
    std::uint64_t force_combination_steps_;
};

/// Assemble the original blocks of a single Cartesian PG shell at the empty
/// start of the growing material wake. The blocks share the same retained q, v,
/// clock side, circulation solve, and mass used in the structural force.
[[nodiscard]] core::Result<CasePgBareJ1System>
assemble_case_pg_bare_j1(const CasePgBareJ1Aero&, const CasePgBareJ1Shell&, CasePgJ1Mass&&,
                         std::uint64_t maximum_force_combination_steps, core::ResourcePlan&,
                         const std::stop_token& = {}) noexcept;

struct CasePgBareJ1Solve {
    const numerics::linear::Scales& scales;
    const numerics::linear::Precision<double>& precision;
    const numerics::linear::Accuracy& algebraic;
    const numerics::linear::Limits& limits;
    const J1InitialAccuracy& original;
    core::RhsGeneration rhs{0};
    std::uint64_t maximum_interval_steps{};
};

/// The qualified physical t0 state of the bare growing wake. The two retained
/// derivatives are the material-birth J1 solve; this record has no older state.
class CasePgBareJ1State {
public:
    [[nodiscard]] const CasePgBareJ1System& initial() const& noexcept {
        return initial_;
    }
    [[nodiscard]] const CasePgBareJ1System& initial() const&& = delete;
    [[nodiscard]] const J1InitialSolution& derivatives() const& noexcept {
        return derivatives_;
    }
    [[nodiscard]] const J1InitialSolution& derivatives() const&& = delete;

private:
    friend core::Result<CasePgBareJ1State> solve_case_pg_bare_j1(CasePgBareJ1System&&,
                                                                 const CasePgBareJ1Solve&,
                                                                 core::ResourcePlan&,
                                                                 const std::stop_token&) noexcept;
    CasePgBareJ1State(CasePgBareJ1System&& initial, J1InitialSolution&& derivatives) noexcept
        : initial_(std::move(initial)), derivatives_(std::move(derivatives)) {}

    CasePgBareJ1System initial_;
    J1InitialSolution derivatives_;
};

/// Consume the assembled start only after the simultaneous solve and all
/// original residual checks succeed in the initial trial's operator context.
[[nodiscard]] core::Result<CasePgBareJ1State>
solve_case_pg_bare_j1(CasePgBareJ1System&&, const CasePgBareJ1Solve&, core::ResourcePlan&,
                      const std::stop_token& = {}) noexcept;

} // namespace uvlas::coupling::detail
