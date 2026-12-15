#include "case_pg_flat_endpoint.hpp"

#include "structure/pg_reference_projection.hpp"

#include <cmath>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
using core::FailureCode;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
constexpr auto operation = core::Operation::AdvanceTrial;
} // namespace

core::Result<PgFlatEndpoint>
PgFlatEndpoint::prepare(const CasePgChart& owner, const CasePgFlatTrialPatch& patch,
                        const PgFlatBdf2Step& step, const aero::detail::GeometryContext& context,
                        aero::detail::P1ActionStamp stamp, core::Precision format,
                        const PgFlatEndpointLimits& limits, core::Workspace& workspace,
                        core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<PgFlatEndpoint> {
            try {
                auto projection = limits.projection;
                projection.cancellation = limits.momentum.assembly.cancellation;
                pg::detail::ReferenceArithmetic math{projection, plan};
                math.cancel();
                if ((format != core::Precision::Binary64 && format != core::Precision::TwoWord) ||
                    !std::isfinite(limits.metres) || limits.metres < 0 ||
                    !std::isfinite(limits.metres_per_second) || limits.metres_per_second < 0 ||
                    !std::isfinite(context.time))
                    partition_fail(FailureCode::InvalidInput);
                const auto& chart = owner.chart();
                const auto free = chart.free_columns().size();
                const auto native = partition_add(free, chart.pivots().size());
                const auto entries = partition_mul(native, 3);
                // Eight source fields, two kinematic arrays and the reduced action;
                // three original residual bounds/derivatives, one chart output,
                // the retained time and one multiplier vector per constraint row.
                const auto rows =
                    static_cast<std::uint64_t>(partition_take(chart.original().info()).rows);
                const auto live = partition_add(
                    partition_add(pg::detail::reference_live_rationals,
                                  partition_add(1, partition_mul(3, rows))),
                    partition_add(partition_mul(33, free), partition_mul(12, native)));
                math.admit(live);
                if (math.compare(step.current.seconds,
                                 pg::detail::reference_binary64(math, context.time)) != 0)
                    partition_fail(FailureCode::StaleGeneration);
                auto call = limits.chart_call;
                call.cancellation = projection.cancellation;
                math.reserve_nested_rationals(call.algebra, live);
                PgFlatEndpoint out{partition_take(evaluate_pg_flat_momentum(
                                       owner, {&patch, 1}, step, limits.momentum, workspace, plan)),
                                   context, stamp, format};
                const pg::ExactRational zero{};
                const pg::detail::PgProjectionComparator comparator{math, zero, 0};
                const auto project = [&](const pg::PgSparseChartInput& input, bool affine,
                                         double tolerance) {
                    const auto lifted =
                        partition_take(affine ? chart.lift(input, call, workspace, plan)
                                              : chart.tangent(input, call, workspace, plan));
                    if (lifted.size() != native)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto cap = pg::detail::reference_binary64(math, tolerance);
                    const auto allocate = [&] {
                        return partition_take(
                            plan.allocate<double>(partition_index(entries), operation));
                    };
                    Field field;
                    field.high = allocate();
                    if (format == core::Precision::TwoWord)
                        field.low = allocate();
                    std::size_t index = 0;
                    for (const auto& point : lifted.values())
                        for (const auto& component : point) {
                            const auto words =
                                pg::detail::pg_project_words(comparator, component, cap, format);
                            field.high.values()[index] = words.high;
                            if (format == core::Precision::TwoWord)
                                field.low.values()[index] = words.low;
                            ++index;
                        }
                    return field;
                };
                out.position_ = project(step.current.position_metres, true, limits.metres);
                out.velocity_ = project(step.current.velocity_metres_per_second, false,
                                        limits.metres_per_second);
                out.delta_position_ = project(step.delta_position, false, limits.metres);
                out.delta_velocity_ = project(step.delta_velocity, false, limits.metres_per_second);
                math.cancel();
                return out;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<PgAeroState> PgFlatEndpoint::checked(const PgAeroState& candidate,
                                                  const Field& position,
                                                  const Field& velocity) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<PgAeroState> {
            const auto matches = [&](const pg::PgCartesianWords& values, const Field& stored) {
                return values.representation == format_ && !stored.high.values().empty() &&
                       std::ranges::equal(values.high, stored.high.values()) &&
                       std::ranges::equal(values.low, stored.low.values());
            };
            if (candidate.patch != momentum_.single_shell || candidate.stamp != stamp_ ||
                candidate.context != context_ || !matches(candidate.position, position) ||
                !matches(candidate.velocity, velocity))
                return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation, {}});
            return PgAeroState{candidate.patch,
                               context_,
                               {format_, position.high.values(), position.low.values()},
                               {format_, velocity.high.values(), velocity.low.values()},
                               stamp_};
        });
}

core::Result<PgAeroState> PgFlatEndpoint::trial(const PgAeroState& candidate) const& noexcept {
    return checked(candidate, position_, velocity_);
}

core::Result<PgAeroState> PgFlatEndpoint::direction(const PgAeroState& candidate) const& noexcept {
    return checked(candidate, delta_position_, delta_velocity_);
}
} // namespace uvlas::coupling::detail
