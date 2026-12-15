#pragma once

#include "case_pg_chart.hpp"
#include "j1_initial_system.hpp"

namespace uvlas::coupling::detail {

class PgAeroTrial;

struct CasePgJ1ConstraintLimits {
    double position_metres, velocity_metres_per_second;
    std::uint64_t maximum_rational_bits, maximum_coefficients, maximum_interval_steps;
};

/// Own the original Case rows and the chart's independent multiplier order.
class CasePgJ1Constraints {
public:
    [[nodiscard]] structure::PgSparseChartIdentity chart() const noexcept {
        return chart_;
    }
    [[nodiscard]] CaseFlowClockQuery clock() const noexcept {
        return clock_;
    }
    [[nodiscard]] std::size_t acceleration() const noexcept {
        return acceleration_;
    }
    [[nodiscard]] std::span<const std::optional<aero::detail::ScaledEnclosure>>
    acceleration_rhs() const& noexcept {
        return rhs_.values();
    }
    [[nodiscard]] auto acceleration_rhs() const&& = delete;
    [[nodiscard]] std::span<const std::size_t> independent() const& noexcept {
        return independent_.values();
    }
    [[nodiscard]] auto independent() const&& = delete;
    [[nodiscard]] J1CartesianConstraints matrix() const& noexcept {
        return {offsets_.values(), columns_.values(), coefficients_.values()};
    }
    [[nodiscard]] auto matrix() const&& = delete;
    [[nodiscard]] std::uint64_t interval_steps() const noexcept {
        return interval_steps_;
    }

    /// Attach only the constraint block to a synchronous initial-system call.
    [[nodiscard]] core::Result<J1InitialRows> bind(J1InitialRows) const& noexcept;
    [[nodiscard]] core::Result<J1InitialRows> bind(J1InitialRows) const&& = delete;

private:
    friend struct CasePgJ1ConstraintBuilder;

    using Enclosures = core::PlannedBuffer<std::optional<aero::detail::ScaledEnclosure>>;
    using Indices = core::PlannedBuffer<std::size_t>;
    CasePgJ1Constraints(structure::PgSparseChartIdentity chart, CaseFlowClockQuery clock,
                        std::size_t acceleration, Enclosures&& coefficients, Enclosures&& rhs,
                        Indices&& offsets, Indices&& columns, Indices&& independent,
                        std::uint64_t interval_steps) noexcept
        : chart_(chart),
          clock_(clock),
          acceleration_(acceleration),
          coefficients_(std::move(coefficients)),
          rhs_(std::move(rhs)),
          offsets_(std::move(offsets)),
          columns_(std::move(columns)),
          independent_(std::move(independent)),
          interval_steps_(interval_steps) {}

    structure::PgSparseChartIdentity chart_;
    CaseFlowClockQuery clock_;
    std::size_t acceleration_;
    Enclosures coefficients_, rhs_;
    Indices offsets_, columns_, independent_;
    std::uint64_t interval_steps_;
};

/// Validate the supplied position and velocity on every original row at the
/// right-hand start node and retain the acceleration constraint at that node.
/// A moving chart requires a second-order support sample; a fixed chart uses
/// its original position right-hand side and zero velocity and acceleration.
[[nodiscard]] core::Result<CasePgJ1Constraints> prepare_case_pg_j1_constraints(
    const CasePgChart&, const case_clock_detail::Grid&, CaseFlowClockQuery,
    const CaseStructuralSupportSample*, structure::PgSparseChartInput position,
    structure::PgSparseChartInput velocity, const CasePgJ1ConstraintLimits&, core::ResourcePlan&,
    std::stop_token = {}) noexcept;

/// Certify the retained words of a bare aerodynamic trial against the matching
/// original Case chart. This entry requires the trial to own the full PG chart.
[[nodiscard]] core::Result<CasePgJ1Constraints>
prepare_case_pg_j1_trial_constraints(const CasePgChart&, const case_clock_detail::Grid&,
                                     const CaseStructuralSupportSample*, const PgAeroTrial&,
                                     const CasePgJ1ConstraintLimits&, core::ResourcePlan&,
                                     std::stop_token = {}) noexcept;

/// Use the chart owned by the prescribed structural support preparation.
[[nodiscard]] core::Result<CasePgJ1Constraints>
prepare_case_pg_j1_trial_constraints(const CaseStructuralSupport&, const case_clock_detail::Grid&,
                                     const CaseStructuralSupportSample&, const PgAeroTrial&,
                                     const CasePgJ1ConstraintLimits&, core::ResourcePlan&,
                                     std::stop_token = {}) noexcept;

} // namespace uvlas::coupling::detail
