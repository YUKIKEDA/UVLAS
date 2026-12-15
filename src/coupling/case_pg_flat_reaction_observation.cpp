#include "case_pg_flat_reaction_observation.hpp"

#include "case_pg_flat_observation_fields.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace schema = io::schema;
using namespace pg::detail;
} // namespace

core::Result<CasePgFlatReactionObservation> CasePgFlatReactionObservation::prepare(
    const io::SiCase& si, const CasePgChart& owner, core::ObservationId id,
    const pg::PgRigidSupportLimits& limits, core::Workspace& workspace,
    core::ResourcePlan& plan) noexcept {
    return partition_entry([&]() -> core::Result<CasePgFlatReactionObservation> {
        ReferenceArithmetic math{limits.arithmetic, plan};
        math.cancel();
        const auto& typed = partition_take(si.source_case()).get();
        const auto source = partition_take(typed.identity());
        const auto chart_source = owner.static_source();
        if (!chart_source || !io::detail::same_identity(source, *chart_source))
            partition_fail(core::FailureCode::StaleGeneration);
        const auto input = partition_take(typed.root());
        if (!std::holds_alternative<schema::AnalysisStatic>(input.analysis.record()))
            partition_fail(core::FailureCode::Unsupported);
        const auto observation = find_case_pg_flat_observation<schema::ObservationReaction>(
            input.observations, id, math);
        const auto basis = observation.basis.record();
        math.admit(reference_live_rationals);
        require_case_pg_flat_observation_condition(si, basis, observation.comparison.record(),
                                                   math);
        constexpr io::SchemaDimension metres{{1, 0, 0, 0}};
        pg::PgCartesianExactPosition origin;
        for (core::Index i = 0; i < 3; ++i)
            origin[static_cast<std::size_t>(i)] = read_case_pg_flat_observation_scalar(
                si, partition_take(observation.origin.at(i)), metres, math);

        const auto chart = partition_take(owner.chart().identity());
        const auto support = pg::PgConstraintId{observation.support.unsigned_value()};
        auto axes = read_flat_observation_axes(si, basis, math);
        auto remaining = limits;
        math.reserve_nested_rationals(remaining.arithmetic.algebra, 9 * axes.size());
        remaining.arithmetic.maximum_scalar_operations -= math.scalar_operations;
        remaining.arithmetic.maximum_partition_visits -= math.partition_visits;
        auto reaction = partition_take(
            CasePgFlatReaction::prepare(owner, support, origin, remaining, workspace, plan));
        math.cancel();
        return CasePgFlatReactionObservation{
            id, source, chart, support, std::move(origin), std::move(reaction), std::move(axes)};
    });
}

core::Result<CasePgFlatReactionObservationSample> CasePgFlatReactionObservation::recover(
    const CasePgChart& owner, pg::PgSparseChartInput accepted, PgFlatOriginalResidual residual,
    const pg::PgReferenceLimits& limits, core::Workspace& workspace,
    core::ResourcePlan& plan) const noexcept {
    auto result = partition_entry([&]() -> core::Result<CasePgFlatReactionObservationSample> {
        ReferenceArithmetic math{limits, plan};
        math.cancel();
        const auto source = owner.static_source();
        if (!source || !io::detail::same_identity(*source, source_) ||
            accepted.identity != chart_ || residual.chart != chart_)
            partition_fail(core::FailureCode::StaleGeneration);
        auto remaining = limits;
        math.reserve_nested_rationals(remaining.algebra, origin_.size() + 9 * axes_.size());
        auto wrench = partition_take(
            reaction_.recover(owner, accepted, residual.values, remaining, workspace, plan));
        math.cancel();
        if (axes_.size() != 0) {
            math.admit();
            math.charge(wrench.work.scalar_operations);
            math.visit(wrench.work.partition_visits);
            express_flat_observation(axes_.values().front(), wrench.force_newtons, math);
            express_flat_observation(axes_.values().front(), wrench.moment_newton_metres, math);
            wrench.work = math.info();
        }
        CasePgFlatReactionObservationSample sample{id_, source_, chart_, support_, {}, wrench.work};
        for (std::size_t i = 0; i < 3; ++i) {
            sample.values[i] = std::move(wrench.force_newtons[i]);
            sample.values[i + 3] = std::move(wrench.moment_newton_metres[i]);
        }
        return sample;
    });
    if (!result)
        result.error().operation = core::Operation::AdvanceTrial;
    return result;
}

} // namespace uvlas::coupling::detail
