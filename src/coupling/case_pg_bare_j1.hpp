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

/// Owns the assembled original rows and the independent multiplier order.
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
    [[nodiscard]] core::Result<J1InitialRows> rows() const& noexcept;
    [[nodiscard]] core::Result<J1InitialRows> rows() const&& = delete;
    [[nodiscard]] std::uint64_t force_combination_steps() const noexcept {
        return force_combination_steps_;
    }

private:
    friend core::Result<CasePgBareJ1System>
    assemble_case_pg_bare_j1(const CasePgBareJ1Aero&, const CasePgBareJ1Shell&, CasePgJ1Mass&&,
                             std::uint64_t, core::ResourcePlan&, const std::stop_token&) noexcept;

    using Enclosures = core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>;
    CasePgBareJ1System(BareMaterialJ1Rows&& aero, CasePgJ1Constraints&& support,
                       CasePgJ1Mass&& mass, Enclosures&& force, std::uint64_t steps) noexcept
        : aero_(std::move(aero)),
          support_(std::move(support)),
          mass_(std::move(mass)),
          force_(std::move(force)),
          force_combination_steps_(steps) {}

    BareMaterialJ1Rows aero_;
    CasePgJ1Constraints support_;
    CasePgJ1Mass mass_;
    Enclosures force_;
    std::uint64_t force_combination_steps_;
};

/// Assemble the original blocks of a single Cartesian PG shell at the empty
/// start of the growing material wake. The blocks share the same retained q, v,
/// clock side, circulation solve, and mass used in the structural force.
[[nodiscard]] core::Result<CasePgBareJ1System>
assemble_case_pg_bare_j1(const CasePgBareJ1Aero&, const CasePgBareJ1Shell&, CasePgJ1Mass&&,
                         std::uint64_t maximum_force_combination_steps, core::ResourcePlan&,
                         const std::stop_token& = {}) noexcept;

} // namespace uvlas::coupling::detail
