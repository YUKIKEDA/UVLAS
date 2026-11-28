#include "case_pg_flat_reaction.hpp"

#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure::detail;
namespace s = structure;
using namespace pg;
using R = s::ExactRational;
using Position = s::PgCartesianExactPosition;
using Enclosure = s::PgMaterialEnclosure;

template <class T>
auto allocate(ReferenceArithmetic& m, std::uint64_t count, core::Operation operation) {
    return partition_take(m.plan.allocate<T>(partition_index(count), operation));
}

const s::PgConstraintSource&
source_for(ReferenceArithmetic& m, const s::PgGlobalConstraints& original, s::PgConstraintId id) {
    for (const auto& source : original.sources()) {
        m.visit(1);
        if (source.kind == s::PgTraceKind::Support && source.id == id)
            return source;
    }
    partition_fail(core::FailureCode::InvalidInput);
}

void accumulate(ReferenceArithmetic& m, Enclosure& sum, const R& weight, const Enclosure& source) {
    if (weight.sign() == 0)
        return;
    const bool reversed = weight.sign() < 0;
    sum.lower = m.add(sum.lower, m.mul(weight, reversed ? source.upper : source.lower));
    sum.upper = m.add(sum.upper, m.mul(weight, reversed ? source.lower : source.upper));
}

void verify_midpoint(ReferenceArithmetic& m, const Enclosure& bound, const R& midpoint) {
    if (m.compare(m.add(bound.lower, bound.upper), m.add(midpoint, midpoint)) != 0)
        partition_fail(core::FailureCode::PrecisionUnresolved);
}
} // namespace

core::Result<CasePgFlatReaction>
CasePgFlatReaction::prepare(const CasePgChart& owner, s::PgConstraintId id, const Position& origin,
                            const s::PgRigidSupportLimits& limits, core::Workspace& workspace,
                            core::ResourcePlan& plan) noexcept {
    constexpr auto operation = core::Operation::PrepareModel;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatReaction> {
            try {
                ReferenceArithmetic m{limits.arithmetic, plan};
                m.cancel();
                if (owner.motion() != nullptr)
                    partition_fail(core::FailureCode::Unsupported);
                const auto& chart = owner.chart();
                const auto identity = partition_take(chart.identity());
                const auto& original = chart.original();
                const auto all_rows = original.original_rows();
                if (all_rows.size() > limits.maximum_original_rows)
                    partition_fail(core::FailureCode::ResourceExceeded);
                const auto& source = source_for(m, original, id);
                if (source.world_components != 7 || source.overlaps == 0)
                    partition_fail(core::FailureCode::Unsupported);
                const auto maximum_patch_visits = owner.patch_count();
                m.visit(maximum_patch_visits);
                const auto shell = partition_take(owner.shell_reference(
                    source.left, maximum_patch_visits, m.limits.cancellation));
                const auto layout = shell.columns();
                const auto shape = shell.patch().translation();
                const auto first = static_cast<std::size_t>(source.first_row);
                const auto count = static_cast<std::size_t>(source.rows);
                const auto free = chart.free_columns().size();
                const auto columns =
                    static_cast<std::uint64_t>(partition_take(original.info()).columns);
                const auto input_slots = partition_add(
                    partition_add(partition_mul(3, all_rows.size()), partition_mul(3, free)),
                    partition_add(shape.size(), 3));
                const auto held = partition_add(input_slots, partition_mul(4, count));
                m.admit(partition_add(held, reference_live_rationals));
                auto support = allocate<Generator>(m, count, operation);
                auto independent = allocate<Position>(m, free, operation);
                auto rhs = allocate<Position>(m, all_rows.size(), operation);
                auto selected = rhs.values().subspan(first, count);
                for (std::size_t i = 0; i < count; ++i) {
                    m.visit(1);
                    auto& generator = support.values()[i];
                    for (const auto& term :
                         partition_take(original.row(partition_index(first + i)))) {
                        m.visit(1);
                        const auto column = term.column - layout.first;
                        if (column < 0 || column >= layout.count)
                            partition_fail(core::FailureCode::StaleGeneration);
                        generator.translation =
                            m.add(generator.translation,
                                  m.mul(term.coefficient, shape[static_cast<std::size_t>(column)]));
                    }
                    selected[i][0] = m.copy(generator.translation);
                    for (std::size_t axis = 0; axis < 3; ++axis)
                        generator.lever[axis] = m.sub(all_rows[first + i].prescribed[axis],
                                                      m.mul(origin[axis], generator.translation));
                }
                const auto lift = [&](std::uint64_t extra) {
                    auto checking = limits.chart_verification;
                    checking.cancellation = m.limits.cancellation;
                    m.reserve_nested_rationals(checking.algebra, partition_add(held, extra));
                    // A lift exists iff this row functional annihilates the
                    // null space of C^T, independent of the multiplier choice.
                    return partition_take(chart.lift_rhs({identity, independent.values()},
                                                         {identity, rhs.values()}, checking,
                                                         workspace, plan));
                };
                auto translation = lift(0);
                m.leaf_limits = m.limits.algebra;
                m.admit(partition_add(partition_add(held, partition_mul(3, columns)),
                                      reference_live_rationals));
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t axis = 0; axis < 3; ++axis)
                        selected[i][axis] = m.copy(support.values()[i].lever[axis]);
                auto lever = lift(partition_mul(3, columns));
                m.cancel();
                return CasePgFlatReaction{identity, first, std::move(support),
                                          std::move(translation), std::move(lever)};
            } catch (const PartitionAbort& rejected) {
                return std::unexpected(
                    core::Failure{rejected.failure.code, operation, rejected.failure.details});
            }
        });
}

core::Result<CasePgFlatWrench>
CasePgFlatReaction::recover(const CasePgChart& owner, s::PgSparseChartInput accepted,
                            std::span<const s::PgShellCartesianEnclosure> residual,
                            const s::PgReferenceLimits& limits, core::Workspace& workspace,
                            core::ResourcePlan& plan) const noexcept {
    constexpr auto operation = core::Operation::AdvanceTrial;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatWrench> {
            try {
                ReferenceArithmetic m{limits, plan};
                m.cancel();
                const auto& chart = owner.chart();
                if (owner.motion() != nullptr || accepted.identity != chart_ ||
                    partition_take(chart.identity()) != chart_ || translation_.size() == 0)
                    partition_fail(core::FailureCode::StaleGeneration);
                if (residual.size() != translation_.size() ||
                    residual.size() != accepted.values.size())
                    partition_fail(core::FailureCode::InvalidInput);
                const auto& original = chart.original();
                const auto rows = original.original_rows();
                // Count retained lifts, accepted placement, original interval and midpoint.
                const auto held = partition_add(partition_mul(18, residual.size()),
                                                partition_mul(4, support_.size()));
                const auto dual_slots =
                    partition_mul(3, partition_add(rows.size(), chart.free_columns().size()));
                m.admit(partition_add(partition_add(held, dual_slots), reference_live_rationals));
                for (std::size_t i = 0; i < support_.size(); ++i) {
                    m.visit(1);
                    Position position;
                    for (const auto& term :
                         partition_take(original.row(partition_index(first_ + i)))) {
                        m.visit(1);
                        const auto& q = accepted.values[static_cast<std::size_t>(term.column)];
                        for (std::size_t axis = 0; axis < 3; ++axis)
                            position[axis] =
                                m.add(position[axis], m.mul(term.coefficient, q[axis]));
                    }
                    for (std::size_t axis = 0; axis < 3; ++axis)
                        if (m.compare(position[axis], rows[first_ + i].prescribed[axis]) != 0)
                            partition_fail(core::FailureCode::GeometryInvalid);
                }

                CasePgFlatWrench result;
                auto midpoint = allocate<Position>(m, residual.size(), operation);
                const auto two = m.constant("2");
                for (std::size_t i = 0; i < residual.size(); ++i) {
                    m.visit(1);
                    const auto& translation = translation_.values()[i][0];
                    const auto& lever = lever_.values()[i];
                    for (std::size_t a = 0; a < 3; ++a) {
                        const auto b = (a + 1) % 3;
                        const auto c = (a + 2) % 3;
                        const auto& value = residual[i][a];
                        const auto order = m.compare(value.lower, value.upper);
                        if (order > 0)
                            partition_fail(core::FailureCode::InvalidInput);
                        midpoint.values()[i][a] = order == 0
                                                      ? m.copy(value.lower)
                                                      : m.div(m.add(value.lower, value.upper), two);
                        accumulate(m, result.force_newtons[a], translation, value);
                        accumulate(m, result.moment_newton_metres[b], lever[c], value);
                        if (lever[b].sign() != 0)
                            accumulate(m, result.moment_newton_metres[c], m.neg(lever[b]), value);
                    }
                }
                auto nested = m.limits;
                nested.maximum_scalar_operations -= m.scalar_operations;
                nested.maximum_partition_visits -= m.partition_visits;
                m.reserve_nested_rationals(nested.algebra,
                                           partition_add(held, reference_live_rationals));
                const auto dual = partition_take(
                    chart.transpose({chart_, midpoint.values()}, nested, workspace, plan));
                m.charge(dual.call_info.scalar_operations);
                m.visit(dual.call_info.partition_visits);

                // Verify the original-row dual directly, with the structure-on-support
                // KKT sign excluded by using R0 and virtual work on the structure.
                Position force, moment;
                for (std::size_t i = 0; i < support_.size(); ++i) {
                    m.visit(1);
                    const auto& row = support_.values()[i];
                    const auto& load = dual.original_multipliers.values()[first_ + i];
                    for (std::size_t a = 0; a < 3; ++a) {
                        const auto b = (a + 1) % 3;
                        const auto c = (a + 2) % 3;
                        force[a] = m.add(force[a], m.mul(row.translation, load[a]));
                        moment[a] = m.add(moment[a], m.sub(m.mul(row.lever[b], load[c]),
                                                           m.mul(row.lever[c], load[b])));
                    }
                }
                for (std::size_t a = 0; a < 3; ++a) {
                    verify_midpoint(m, result.force_newtons[a], force[a]);
                    verify_midpoint(m, result.moment_newton_metres[a], moment[a]);
                }
                m.cancel();
                result.work = m.info();
                return result;
            } catch (const PartitionAbort& rejected) {
                return std::unexpected(
                    core::Failure{rejected.failure.code, operation, rejected.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
