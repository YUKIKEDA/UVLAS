#include "case_pg_flat_convergence.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_projection.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace ls = numerics::linear;
namespace schema = io::schema;
using R = pg::ExactRational;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;

constexpr auto operation = core::Operation::AdvanceTrial;
constexpr io::SchemaDimension dimensionless{{0, 0, 0, 0}}, seconds{{0, 0, 1, 0}},
    metres{{1, 0, 0, 0}}, force{{1, 1, -2, 0}}, moment{{2, 1, -2, 0}};
using Group = decltype(std::declval<schema::ErrorGroupRequired>().kind.selected());

template <class Field>
R nonnegative_si(const io::SiCase& source, Field field, io::SchemaDimension units,
                 ReferenceArithmetic& math) {
    math.charge();
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(core::FailureCode::InvalidInput);
    auto number = partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
    if (number.sign() < 0)
        partition_fail(core::FailureCode::InvalidInput);
    return number;
}

template <class Field>
R component_budget(const io::SiCase& source, const Field& budget, core::Index axis, const R& scale,
                   io::SchemaDimension units, ReferenceArithmetic& math) {
    const auto absolute =
        nonnegative_si(source, partition_take(budget.absolute.at(axis)), units, math);
    const auto relative =
        nonnegative_si(source, partition_take(budget.relative.at(axis)), dimensionless, math);
    return math.add(absolute, math.mul(relative, scale));
}

using BudgetGroups = decltype(std::declval<schema::ObservationBudget>().groups);

std::optional<schema::ErrorGroupRequired> group_budget(const BudgetGroups& groups, Group kind,
                                                       ReferenceArithmetic& math) {
    auto representative = kind;
    for (core::Index i = 0; std::cmp_less(i, groups.size()); ++i) {
        math.visit(1);
        const auto group = partition_take(groups.at(i)).record();
        if (const auto* cover = std::get_if<schema::ErrorGroupCoveredBy>(&group);
            cover != nullptr && cover->kind.selected() == kind) {
            representative = cover->representative.selected();
            break;
        }
    }
    for (core::Index i = 0; std::cmp_less(i, groups.size()); ++i) {
        math.visit(1);
        const auto group = partition_take(groups.at(i)).record();
        if (const auto* required = std::get_if<schema::ErrorGroupRequired>(&group);
            required != nullptr && required->kind.selected() == representative)
            return *required;
    }
    return {};
}

template <class Observation>
void fill_limit(const io::SiCase& source, const Observation& observation,
                CasePgFlatObservationKind kind, const R& twenty, CasePgFlatObservationLimit& result,
                ReferenceArithmetic& math) {
    const auto basis = observation.basis.record();
    const auto* world = std::get_if<schema::BasisWorldMaterial>(&basis);
    const auto comparison = observation.comparison.record();
    if (world == nullptr || world->kind.selected() != decltype(world->kind.selected())::ItemWorld ||
        comparison.statistic.selected() !=
            decltype(comparison.statistic.selected())::ItemInstantaneous ||
        comparison.side.selected() != decltype(comparison.side.selected())::ItemRight)
        partition_fail(core::FailureCode::Unsupported);
    for (core::Index i = 0; i < 2; ++i)
        if (nonnegative_si(source, partition_take(comparison.window.at(i)), seconds, math).sign() !=
            0)
            partition_fail(core::FailureCode::Unsupported);

    result.id = core::ObservationId{observation.id.unsigned_value()};
    result.kind = kind;
    const auto budget = observation.budget.record();
    const auto iterative = group_budget(budget.groups, Group::ItemNewton, math);
    const auto algebra = group_budget(budget.groups, Group::ItemAlgebra, math);
    if (!iterative || !algebra)
        partition_fail(core::FailureCode::Unsupported);
    for (core::Index i = 0; std::cmp_less(i, result.components()); ++i) {
        const auto units = kind == CasePgFlatObservationKind::Displacement ? metres
                           : i < 3                                         ? force
                                                                           : moment;
        const auto scale = nonnegative_si(source, partition_take(budget.scale.at(i)), units, math);
        if (scale.sign() <= 0)
            partition_fail(core::FailureCode::InvalidInput);
        auto share = math.div(component_budget(source, budget, i, scale, units, math), twenty);
        if (iterative->kind.selected() != algebra->kind.selected()) {
            const auto debit = component_budget(source, *algebra, i, scale, units, math);
            share = math.sub(share, debit);
            if (share.sign() < 0)
                partition_fail(core::FailureCode::PrecisionUnresolved);
        }
        auto iteration_budget = component_budget(source, *iterative, i, scale, units, math);
        result.tolerance[static_cast<std::size_t>(i)] = math.compare(share, iteration_budget) < 0
                                                            ? std::move(share)
                                                            : std::move(iteration_budget);
    }
}

R magnitude_upper(const pg::PgMaterialEnclosure& value, ReferenceArithmetic& math) {
    if (math.compare(value.lower, value.upper) > 0)
        partition_fail(core::FailureCode::InvalidInput);
    auto lower = math.abs(value.lower);
    auto upper = math.abs(value.upper);
    return math.compare(lower, upper) > 0 ? std::move(lower) : std::move(upper);
}

void raise_max(R& bound, R&& value, ReferenceArithmetic& math) {
    if (math.compare(value, bound) > 0)
        bound = std::move(value);
}

void observe_change(std::span<const CasePgFlatObservationLimit> limits,
                    const CasePgFlatConvergenceSamples& current,
                    const CasePgFlatConvergenceSamples* previous,
                    CasePgFlatConvergenceReport& report, ReferenceArithmetic& math) {
    if (current.observations.size() != limits.size() ||
        (previous && previous->observations.size() != limits.size()))
        partition_fail(core::FailureCode::InvalidInput);
    report.observations = previous != nullptr || report.exact_zero_correction;
    for (std::size_t i = 0; i < limits.size(); ++i) {
        math.visit(1);
        const auto& declaration = limits[i];
        const auto& values = current.observations[i];
        const auto* before = previous ? &previous->observations[i] : nullptr;
        if (values.id != declaration.id || (before && before->id != declaration.id))
            partition_fail(core::FailureCode::StaleGeneration);
        if (values.values.size() != declaration.components() ||
            (before && before->values.size() != declaration.components()))
            partition_fail(core::FailureCode::InvalidInput);
        for (std::size_t axis = 0; axis < values.values.size(); ++axis) {
            const auto& value = values.values[axis];
            if (math.compare(value.lower, value.upper) > 0)
                partition_fail(core::FailureCode::InvalidInput);
            if (!before)
                continue;
            const auto& earlier = before->values[axis];
            if (math.compare(earlier.lower, earlier.upper) > 0)
                partition_fail(core::FailureCode::InvalidInput);
            const pg::PgMaterialEnclosure difference{math.sub(value.lower, earlier.upper),
                                                     math.sub(value.upper, earlier.lower)};
            if (math.compare(magnitude_upper(difference, math), declaration.tolerance[axis]) > 0) {
                report.observations = false;
                if (!report.first_failed_observation)
                    report.first_failed_observation = declaration.id;
            }
        }
    }
}

bool constraints_fit(const CasePgFlatNewtonPolicy& policy, const pg::PgSparseChart& chart,
                     pg::PgSparseChartInput placement, const pg::PgReferenceLimits& constraint_call,
                     core::Workspace& workspace, ReferenceArithmetic& math) {
    const auto rows = partition_take(chart.original().residual(
        {chart.original().layout(), placement.values}, constraint_call, workspace, math.plan));
    if (rows.size() == 0)
        return true;
    if (!policy.constraint_scales())
        partition_fail(core::FailureCode::StaleGeneration);
    // The fixed chart has exact positions and exact full-depth trace equations.
    // Exact zero on every original row qualifies the physical constraint
    // budget without identifying a trace polynomial coefficient with a point.
    bool fit = true;
    for (const auto& row : rows.values()) {
        math.visit(1);
        for (const auto& component : row)
            if (component.sign() != 0)
                fit = false;
    }
    return fit;
}

} // namespace

core::Result<CasePgFlatConvergence>
CasePgFlatConvergence::prepare(const io::SiCase& source, const CasePgFlatNewtonPolicy& policy,
                               const pg::PgReferenceLimits& limits,
                               core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        core::Operation::PrepareModel, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatConvergence> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                const auto& checked = partition_take(source.source_case()).get();
                const auto identity = partition_take(checked.identity());
                if (!io::detail::same_identity(policy.source(), identity))
                    partition_fail(core::FailureCode::StaleGeneration);
                if (policy.free_columns().empty())
                    partition_fail(core::FailureCode::InvalidInput);
                const auto observations = partition_take(checked.root()).observations;
                math.admit(partition_add(32, partition_mul(6, observations.size())));
                const auto twenty = math.constant("20");
                auto tolerances = partition_take(plan.allocate<CasePgFlatObservationLimit>(
                    partition_index(observations.size()), core::Operation::PrepareModel));
                std::size_t count = 0;
                for (core::Index i = 0; std::cmp_less(i, observations.size()); ++i) {
                    math.visit(1);
                    const auto observation = partition_take(observations.at(i)).record();
                    if (const auto* point = std::get_if<schema::ObservationPoint>(&observation)) {
                        if (point->quantity.selected() !=
                            decltype(point->quantity.selected())::ItemDisplacement)
                            partition_fail(core::FailureCode::Unsupported);
                        fill_limit(source, *point, CasePgFlatObservationKind::Displacement, twenty,
                                   tolerances.values()[count++], math);
                    } else if (const auto* reaction =
                                   std::get_if<schema::ObservationReaction>(&observation)) {
                        fill_limit(source, *reaction, CasePgFlatObservationKind::Reaction, twenty,
                                   tolerances.values()[count++], math);
                    } else if (!std::holds_alternative<schema::ObservationMode>(observation)) {
                        partition_fail(core::FailureCode::Unsupported);
                    }
                }
                if (count == 0)
                    partition_fail(core::FailureCode::InvalidInput);
                return CasePgFlatConvergence{identity, policy.chart_identity(),
                                             std::move(tolerances), count};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<CasePgFlatConvergenceReport> CasePgFlatConvergence::evaluate(
    const CasePgFlatNewtonPolicy& policy, const pg::PgSparseChart& chart,
    pg::PgSparseChartInput placement, const pg::detail::PgFlatReducedSystem& reduced,
    const R& fixed_scaled_force_reference_lower,
    const pg::detail::PgFlatNewtonCorrection& correction,
    const CasePgFlatConvergenceSamples& current, const CasePgFlatConvergenceSamples* previous,
    const pg::PgReferenceLimits& arithmetic, const pg::PgReferenceLimits& constraint_call,
    core::Workspace& workspace, core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatConvergenceReport> {
            try {
                ReferenceArithmetic math{arithmetic, plan};
                math.cancel();
                const auto valid = [&](const CasePgFlatConvergenceSamples& samples) {
                    return samples.chart == chart_ &&
                           io::detail::same_identity(samples.source, source_);
                };
                const auto& certificate = correction.solution.certificate();
                if (!io::detail::same_identity(policy.source(), source_) ||
                    policy.chart_identity() != chart_ ||
                    partition_take(chart.identity()) != chart_ || placement.identity != chart_ ||
                    reduced.chart() != chart_ || !valid(current) ||
                    (previous && (!valid(*previous) || previous->trial == current.trial)) ||
                    certificate.context().trial != current.trial ||
                    certificate.context().time != 0 ||
                    certificate.rhs_buffer_generation() != reduced.projected_rhs().generation() ||
                    certificate.orientation() != ls::LinearSystemOrientation::Original)
                    partition_fail(core::FailureCode::StaleGeneration);
                if (count_ == 0 || limits_.size() < count_ ||
                    fixed_scaled_force_reference_lower.sign() < 0)
                    partition_fail(core::FailureCode::InvalidInput);

                const auto columns = policy.free_columns();
                const auto blocks = policy.original_layout();
                const auto scales = policy.shell_scales();
                const auto& step = correction.solution.values();
                const auto rhs = reduced.original_rhs();
                if (rhs.size() != partition_mul(columns.size(), 3) ||
                    !std::cmp_equal(rhs.size(), step.shape().rows) || step.shape().columns != 1 ||
                    scales.size() != blocks.size())
                    partition_fail(core::FailureCode::InvalidInput);
                math.admit(partition_add(64, partition_mul(6, count_)));
                const auto& tolerances = policy.newton();
                const auto allowance =
                    math.add(tolerances.absolute,
                             math.mul(tolerances.relative, fixed_scaled_force_reference_lower));
                CasePgFlatConvergenceReport report{false, false, false, false, false, {}, {}, {}};
                std::size_t block = 0;
                for (std::size_t i = 0; i < columns.size(); ++i) {
                    math.visit(1);
                    while (block < blocks.size() &&
                           columns[i] - blocks[block].first >= blocks[block].count) {
                        math.visit(1);
                        ++block;
                    }
                    if (block == blocks.size() || columns[i] < blocks[block].first)
                        partition_fail(core::FailureCode::StaleGeneration);
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const auto at = 3 * i + axis;
                        const auto magnitude = magnitude_upper(rhs[at], math);
                        const auto displacement =
                            pg::detail::pg_flat_correction_entry(step, at, math);
                        raise_max(report.scaled_force_upper,
                                  math.div(magnitude, scales[block].force[axis]), math);
                        raise_max(report.scaled_correction,
                                  math.div(math.abs(displacement), scales[block].position[axis]),
                                  math);
                    }
                }
                report.force =
                    math.compare(report.scaled_force_upper, allowance) <= 0 &&
                    math.compare(report.scaled_force_upper, tolerances.force_balance_cap) <= 0;
                report.exact_zero_correction = report.scaled_correction.sign() == 0;
                report.correction =
                    math.compare(report.scaled_correction, tolerances.correction) <= 0;
                observe_change(observation_limits(), current, previous, report, math);
                auto constraint_limits = constraint_call;
                constraint_limits.cancellation = arithmetic.cancellation;
                math.reserve_nested_rationals(constraint_limits.algebra,
                                              partition_add(6, partition_mul(6, count_)));
                report.constraints =
                    constraints_fit(policy, chart, placement, constraint_limits, workspace, math);
                math.cancel();
                return report;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
