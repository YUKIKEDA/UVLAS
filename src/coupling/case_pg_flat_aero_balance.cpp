#include "case_pg_flat_aero_balance.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
using core::FailureCode;
using pg::ExactRational;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;
constexpr auto operation = core::Operation::AdvanceTrial;

ExactRational word(double value, ReferenceArithmetic& math) {
    math.charge();
    return partition_take(ExactRational::from_binary64(value, math.leaf_limits, math.plan));
}

void subtract_force(pg::PgMaterialEnclosure& target, const aero::detail::ScaledEnclosure& force,
                    ReferenceArithmetic& math) {
    const auto words = force.center();
    const auto* single = std::get_if<aero::detail::SingleWord>(&words);
    const auto center = single
                            ? word(single->value, math)
                            : math.add(word(std::get<aero::detail::DoubleWord>(words).high, math),
                                       word(std::get<aero::detail::DoubleWord>(words).low, math));
    const auto radius = word(force.radius(), math);
    // Scale the radius with the same power of two without rounding either word.
    auto factor = math.constant("1");
    auto base = math.constant("2");
    const auto exponent = static_cast<std::int64_t>(force.exponent());
    for (auto bits = static_cast<std::uint64_t>(exponent < 0 ? -exponent : exponent); bits;
         bits >>= 1U) {
        if (bits & 1U)
            factor = math.mul(factor, base);
        if (bits > 1)
            base = math.square(base);
    }
    const auto scaled = [&](const ExactRational& x) {
        return exponent < 0 ? math.div(x, factor) : math.mul(x, factor);
    };
    target.lower = math.sub(target.lower, scaled(math.add(center, radius)));
    target.upper = math.sub(target.upper, scaled(math.sub(center, radius)));
}
} // namespace

core::Result<PgFlatAeroBalance>
assemble_pg_flat_aero_balance(const PgFlatMomentum& structural, const CaseStaticPgPointPatch& shell,
                              const CaseMaterialSurfaceModel& model,
                              const DiscreteKnownLoads& loads,
                              const pg::PgPreparedReferenceProjection& projection,
                              const PgFlatAeroLimits& limits, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<PgFlatAeroBalance> {
            try {
                ReferenceArithmetic math{limits.assembly, plan};
                math.cancel();
                const auto source = partition_take(loads.source());
                const auto patch = partition_take(shell.patch().info()).identity;
                const auto n = shell.patch().reference_coordinates().size();
                if (!structural.single_shell || *structural.single_shell != patch ||
                    !io::detail::same_identity(shell.source(), structural.source) ||
                    structural.original_newtons.size() != n ||
                    structural.original_delta.size() != n)
                    partition_fail(FailureCode::StaleGeneration);
                if (!loads.original_count())
                    partition_fail(FailureCode::InvalidInput);
                if (loads.original_count() > limits.maximum_contributions)
                    partition_fail(FailureCode::ResourceExceeded);
                const auto live =
                    partition_add(pg::detail::reference_live_rationals, partition_mul(30, n));
                math.admit(live);
                if (math.compare(structural.seconds, word(source.context.time, math)) != 0)
                    partition_fail(FailureCode::StaleGeneration);
                auto projection_call = limits.projection_call;
                projection_call.cancellation = limits.assembly.cancellation;
                math.reserve_nested_rationals(projection_call.algebra, live);
                auto transfer = limits.transfer_call;
                transfer.cancellation = limits.assembly.cancellation;
                const auto allocate = [&]() {
                    return partition_take(plan.allocate<pg::PgShellCartesianEnclosure>(
                        partition_index(n), operation));
                };
                auto residual = allocate();
                auto direction = allocate();
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t k = 0; k < 3; ++k) {
                        const auto& a = structural.original_newtons.values()[i][k];
                        const auto& b = structural.original_delta.values()[i][k];
                        residual.values()[i][k] = {math.copy(a.lower), math.copy(a.upper)};
                        direction.values()[i][k] = {math.copy(b), math.copy(b)};
                    }
                std::size_t count = 0;
                for (std::size_t i = 0; i < loads.original_count(); ++i) {
                    math.visit(1);
                    const auto route = partition_take(model.load_route(loads, i));
                    const auto* owner = std::get_if<CaseStructuralAeroLoadRoute>(&route);
                    if (!owner)
                        continue;
                    if (owner->patch != patch ||
                        owner->corner.surface.shell_id != shell.shell().value() ||
                        !io::detail::same_identity(owner->corner.surface.source, shell.source()))
                        partition_fail(FailureCode::StaleGeneration);
                    const auto add = [&](auto& result,
                                         const CaseMaterialOriginalEnclosedForce& force) {
                        if (force.force.size() != n || force.patch != patch)
                            partition_fail(FailureCode::StaleGeneration);
                        for (std::size_t j = 0; j < n; ++j) {
                            const auto& row = force.force.values()[j];
                            if (!row)
                                partition_fail(FailureCode::InvalidInput);
                            for (std::size_t k = 0; k < 3; ++k)
                                subtract_force(result.values()[j][k], (*row)[k], math);
                        }
                    };
                    add(residual, partition_take(model.pullback(loads, i, shell.patch(), projection,
                                                                projection_call, transfer, plan)));
                    add(direction,
                        partition_take(model.pullback_direction(loads, i, shell.patch(), projection,
                                                                projection_call, transfer, plan)));
                    ++count;
                }
                if (count == 0)
                    partition_fail(FailureCode::InvalidInput);
                math.cancel();
                return PgFlatAeroBalance{
                    structural.chart,     source, std::move(residual),
                    std::move(direction), count,  loads.original_count() - count};
            } catch (const pg::detail::PartitionAbort& failure) {
                return std::unexpected(
                    core::Failure{failure.failure.code, operation, failure.failure.details});
            }
        });
}

core::Result<PgFlatMomentumDual>
reduce_pg_flat_aero_balance(const CasePgChart& owner, const PgFlatAeroBalance& input,
                            const structure::PgReferenceLimits& assembly,
                            const structure::PgReferenceLimits& chart_call,
                            core::Workspace& workspace, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<PgFlatMomentumDual> {
            try {
                ReferenceArithmetic math{assembly, plan};
                math.cancel();
                const auto& chart = owner.chart();
                const auto id = partition_take(chart.identity());
                if (owner.motion() != nullptr || id != input.chart)
                    partition_fail(FailureCode::StaleGeneration);
                const auto info = partition_take(chart.original().info());
                const auto count = input.residual.size();
                const auto free = chart.free_columns().size();
                if (!info.common_cartesian || !std::cmp_equal(info.columns, count) ||
                    count != input.direction.size())
                    partition_fail(FailureCode::InvalidInput);
                // Two XYZ interval fields in each space, plus the lifted and free unit.
                const auto live = partition_mul(15, partition_add(count, free));
                math.admit(partition_add(live, pg::detail::reference_live_rationals));
                auto call = chart_call;
                call.cancellation = assembly.cancellation;
                math.reserve_nested_rationals(call.algebra, live);
                for (const auto rows : {input.residual.values(), input.direction.values()})
                    for (const auto& row : rows)
                        for (const auto& force : row)
                            if (math.compare(force.lower, force.upper) > 0)
                                partition_fail(FailureCode::InvalidInput);
                auto unit = partition_take(
                    plan.allocate<pg::PgCartesianExactPosition>(partition_index(free), operation));
                const auto allocate = [&] {
                    return partition_take(plan.allocate<pg::PgShellCartesianEnclosure>(
                        partition_index(free), operation));
                };
                auto residual = allocate();
                auto direction = allocate();
                const auto one = math.constant("1");
                for (std::size_t j = 0; j < free; ++j) {
                    math.visit(1);
                    unit.values()[j][0] = math.copy(one);
                    const auto lifted =
                        partition_take(chart.tangent({id, unit.values()}, call, workspace, plan));
                    unit.values()[j][0] = {};
                    if (lifted.size() != count)
                        partition_fail(FailureCode::StaleGeneration);
                    for (std::size_t i = 0; i < count; ++i) {
                        math.visit(1);
                        const auto& coefficient = lifted.values()[i][0];
                        const auto sign = coefficient.sign();
                        if (sign == 0)
                            continue;
                        const auto accumulate = [&](pg::PgShellCartesianEnclosure& out,
                                                    const pg::PgShellCartesianEnclosure& original) {
                            for (std::size_t k = 0; k < 3; ++k) {
                                const auto& force = original[k];
                                out[k].lower = math.add(
                                    out[k].lower,
                                    math.mul(coefficient, sign > 0 ? force.lower : force.upper));
                                out[k].upper = math.add(
                                    out[k].upper,
                                    math.mul(coefficient, sign > 0 ? force.upper : force.lower));
                            }
                        };
                        accumulate(residual.values()[j], input.residual.values()[i]);
                        accumulate(direction.values()[j], input.direction.values()[i]);
                    }
                }
                math.cancel();
                return PgFlatMomentumDual{id, input.loads, std::move(residual),
                                          std::move(direction)};
            } catch (const pg::detail::PartitionAbort& failure) {
                return std::unexpected(
                    core::Failure{failure.failure.code, operation, failure.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
