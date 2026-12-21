#include "case_pg_flat_equilibrium.hpp"

#include "case_pg_flat_displacement.hpp"
#include "case_pg_flat_reaction_observation.hpp"
#include "case_pg_flat_replay.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
namespace {
namespace ls = numerics::linear;
namespace pg = structure;
using core::FailureCode;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
constexpr auto operation = core::Operation::AdvanceTrial;
using Observation = std::variant<std::monostate, CasePgFlatDisplacement, CasePgFlatPosition,
                                 CasePgFlatReactionObservation>;

core::PlannedBuffer<Observation>
prepare_observations(const io::SiCase& source, const CasePgChart& chart,
                     std::span<const CasePgFlatObservationLimit> observations,
                     const CasePgFlatEquilibriumLimits& limits, core::Workspace& workspace,
                     core::ResourcePlan& plan) {
    auto prepared =
        partition_take(plan.allocate<Observation>(partition_index(observations.size()), operation));
    for (std::size_t index = 0; index < observations.size(); ++index) {
        const auto& declaration = observations[index];
        if (declaration.kind == CasePgFlatObservationKind::Displacement) {
            prepared.values()[index] = partition_take(CasePgFlatDisplacement::prepare(
                source, chart, declaration.id, limits.trial.arithmetic, plan));
        } else if (declaration.kind == CasePgFlatObservationKind::Position) {
            prepared.values()[index] = partition_take(CasePgFlatPosition::prepare(
                source, chart, declaration.id, limits.trial.arithmetic, plan));
        } else {
            prepared.values()[index] = partition_take(CasePgFlatReactionObservation::prepare(
                source, chart, declaration.id, limits.reaction, workspace, plan));
        }
    }
    return prepared;
}

struct Observations {
    core::PlannedBuffer<CasePgFlatEquilibriumObservation> values;
    core::PlannedBuffer<CasePgFlatConvergenceObservation> views;
};

Observations recover_observations(const CasePgChart& chart, const CasePgFlatIterate& iterate,
                                  std::span<const Observation> prepared,
                                  const pg::PgReferenceLimits& limits, core::Workspace& workspace,
                                  core::ResourcePlan& plan) {
    const auto count = partition_index(prepared.size());
    auto values = partition_take(plan.allocate<CasePgFlatEquilibriumObservation>(count, operation));
    auto views = partition_take(plan.allocate<CasePgFlatConvergenceObservation>(count, operation));
    for (std::size_t index = 0; index < prepared.size(); ++index) {
        const auto& observer = prepared[index];
        auto& value = values.values()[index];
        if (const auto* displacement = std::get_if<CasePgFlatDisplacement>(&observer)) {
            auto observed =
                partition_take(displacement->recover(chart, iterate.placement(), limits, plan));
            value.id = observed.id;
            value.kind = CasePgFlatObservationKind::Displacement;
            std::move(observed.displacement_metres.begin(), observed.displacement_metres.end(),
                      value.values.begin());
            views.values()[index] = {value.id, std::span{value.values}.first(3)};
        } else if (const auto* position = std::get_if<CasePgFlatPosition>(&observer)) {
            auto observed =
                partition_take(position->recover(chart, iterate.placement(), limits, plan));
            value.id = position->id();
            value.kind = CasePgFlatObservationKind::Position;
            std::move(observed.begin(), observed.end(), value.values.begin());
            views.values()[index] = {value.id, std::span{value.values}.first(3)};
        } else {
            const auto* reaction = std::get_if<CasePgFlatReactionObservation>(&observer);
            if (!reaction)
                partition_fail(FailureCode::StaleGeneration);
            auto observed = partition_take(reaction->recover(
                chart, iterate.placement(), iterate.trial().residual(), limits, workspace, plan));
            value = {observed.id, CasePgFlatObservationKind::Reaction, std::move(observed.values)};
            views.values()[index] = {value.id, value.values};
        }
    }
    return {std::move(values), std::move(views)};
}

ls::Context linear_context(const CasePgFlatEquilibriumLinear& linear, std::uint64_t iteration,
                           core::TrialId trial) {
    auto context = linear.seed;
    context.trial = trial;
    context.cache.matrix =
        core::NumericalGeneration{partition_add(context.cache.matrix.value(), iteration)};
    context.cache.sparsity =
        core::SparsityGeneration{partition_add(context.cache.sparsity.value(), iteration)};
    return context;
}
} // namespace

bool CasePgFlatEquilibriumIdentity::same_result(
    const CasePgFlatEquilibriumIdentity& other) const noexcept {
    return owner_ && owner_ == other.owner_ && io::detail::same_identity(source, other.source) &&
           chart == other.chart && context == other.context;
}

CasePgFlatEquilibriumAccepted::CasePgFlatEquilibriumAccepted(
    CasePgFlatEquilibriumIdentity identity, CasePgFlatIterate&& iterate,
    core::PlannedBuffer<CasePgFlatEquilibriumObservation>&& observations,
    CasePgFlatConvergence&& observation_policy, CasePgFlatConvergenceReport&& convergence,
    pg::detail::PgFlatSparseTangent&& stiffness, pg::detail::PgFlatReducedSystem&& reduced) noexcept
    : identity_(std::move(identity)),
      iterate_(std::move(iterate)),
      observations_(std::move(observations)),
      observation_policy_(std::move(observation_policy)),
      convergence_(std::move(convergence)),
      original_stiffness_(std::move(stiffness)),
      reduced_(std::move(reduced)) {}

class CasePgFlatEquilibriumPublisher {
public:
    static CasePgFlatEquilibriumAccepted
    publish(const io::SchemaIdentity& source, const pg::PgSparseChartIdentity& chart,
            const numerics::linear::Context& context, CasePgFlatIterate&& iterate,
            core::PlannedBuffer<CasePgFlatEquilibriumObservation>&& observations,
            CasePgFlatConvergence&& observation_policy, CasePgFlatConvergenceReport&& convergence,
            pg::detail::PgFlatSparseTangent&& stiffness, pg::detail::PgFlatReducedSystem&& reduced,
            core::ResourcePlan& plan) {
        auto token = partition_take(plan.allocate<std::byte>(1, operation));
        auto owner = std::make_shared<const core::PlannedBuffer<std::byte>>(std::move(token));
        return {CasePgFlatEquilibriumIdentity{source, chart, context, std::move(owner)},
                std::move(iterate),
                std::move(observations),
                std::move(observation_policy),
                std::move(convergence),
                std::move(stiffness),
                std::move(reduced)};
    }
};

core::Result<CasePgFlatEquilibriumMassAction> CasePgFlatEquilibriumAccepted::mass_action(
    const CasePgFlatEquilibriumIdentity& expected, const CasePgChart& owner,
    pg::PgSparseChartInput direction, const pg::PgReferenceLimits& chart_limits,
    const pg::PgReferenceLimits& mass_limits, core::Workspace& workspace,
    core::ResourcePlan& plan) const noexcept {
    constexpr auto mass_operation = core::Operation::LinearizeEquilibrium;
    return core::guard_entry(
        mass_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatEquilibriumMassAction> {
            try {
                if (chart_limits.cancellation.stop_requested() ||
                    mass_limits.cancellation.stop_requested())
                    partition_fail(FailureCode::Cancelled);
                const auto source = owner.static_source();
                const auto& chart = owner.chart();
                if (!source || !io::detail::same_identity(*source, identity_.source) ||
                    !identity_.same_result(expected) || direction.identity != identity_.chart ||
                    partition_take(chart.identity()) != identity_.chart)
                    partition_fail(FailureCode::StaleGeneration);
                const auto original =
                    partition_take(chart.tangent(direction, chart_limits, workspace, plan));
                auto mass = partition_take(iterate_.trial().original_mass_action(
                    {identity_.chart, original.values()}, mass_limits, plan));
                if (mass.chart != identity_.chart)
                    partition_fail(FailureCode::StaleGeneration);
                auto dual = partition_take(
                    chart.transpose({identity_.chart, mass.original_kg_metres.values()},
                                    chart_limits, workspace, plan));
                if (mass_limits.cancellation.stop_requested())
                    partition_fail(FailureCode::Cancelled);
                return CasePgFlatEquilibriumMassAction{identity_, std::move(mass.mass_kg),
                                                       std::move(dual.independent_force)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, mass_operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatReducedMass> CasePgFlatEquilibriumAccepted::reduced_mass(
    const CasePgFlatEquilibriumIdentity& expected, const CasePgChart& owner,
    core::Index maximum_order, std::uint64_t maximum_entries,
    const pg::PgReferenceLimits& chart_limits, const pg::PgReferenceLimits& mass_limits,
    core::Workspace& workspace, core::ResourcePlan& plan) const noexcept {
    constexpr auto mass_operation = core::Operation::LinearizeEquilibrium;
    return core::guard_entry(
        mass_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatReducedMass> {
            try {
                pg::detail::ReferenceArithmetic math{mass_limits, plan};
                math.cancel();
                if (maximum_order < 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto free = owner.chart().free_columns().size();
                if (std::cmp_greater(free, maximum_order))
                    partition_fail(FailureCode::ResourceExceeded);
                if (!std::cmp_equal(partition_mul(free, 3), reduced_.center().rows()))
                    partition_fail(FailureCode::StaleGeneration);
                const auto width = partition_add(free, 1);
                const auto entries =
                    free % 2 == 0 ? partition_mul(free / 2, width) : partition_mul(free, width / 2);
                if (entries > maximum_entries)
                    partition_fail(FailureCode::ResourceExceeded);
                const auto held = partition_add(entries, partition_add(partition_mul(3, free), 4));
                math.admit(partition_add(held, pg::detail::reference_live_rationals));
                auto table = partition_take(
                    plan.allocate<pg::ExactRational>(partition_index(entries), mass_operation));
                auto direction = partition_take(plan.allocate<pg::PgCartesianExactPosition>(
                    partition_index(free), mass_operation));
                auto chart_call = chart_limits;
                auto mass_call = mass_limits;
                math.reserve_nested_rationals(chart_call.algebra, held);
                math.reserve_nested_rationals(mass_call.algebra, held);
                auto apply = [&] {
                    return partition_take(mass_action(expected, owner,
                                                      {identity_.chart, direction.values()},
                                                      chart_call, mass_call, workspace, plan));
                };
                pg::ExactRational mass;
                if (free == 0)
                    mass = std::move(apply().total_mass_kg);
                std::array<pg::ExactRational, 3> unit{math.constant("1"), math.constant("1"),
                                                      math.constant("1")};
                std::size_t diagonal = 0;
                // The scalar chart factor and reference-volume mass act identically on
                // each world component. Pack three different columns into one application.
                for (std::size_t first = 0; first < free;) {
                    const auto count = std::min(unit.size(), free - first);
                    for (std::size_t axis = 0; axis < count; ++axis)
                        direction.values()[first + axis][axis] = std::move(unit[axis]);
                    auto result = apply();
                    for (std::size_t axis = 0; axis < count; ++axis)
                        unit[axis] = std::move(direction.values()[first + axis][axis]);
                    if (first == 0)
                        mass = std::move(result.total_mass_kg);
                    else if (result.total_mass_kg != mass)
                        partition_fail(FailureCode::StaleGeneration);
                    auto rows = result.reduced_kg_metres.values();
                    if (rows.size() != free)
                        partition_fail(FailureCode::StaleGeneration);
                    for (std::size_t axis = 0; axis < count; ++axis) {
                        const auto col = first + axis;
                        const auto above = diagonal - col;
                        for (std::size_t row = 0; row < col; ++row) {
                            math.cancel();
                            if (table.values()[above + row] != rows[row][axis])
                                partition_fail(FailureCode::InvalidInput);
                        }
                        auto slot = diagonal;
                        for (std::size_t row = col; row < free; ++row) {
                            math.cancel();
                            table.values()[slot] = std::move(rows[row][axis]);
                            if (row + 1 < free)
                                slot += row + 1;
                        }
                        if (col + 1 < free)
                            diagonal += col + 2;
                    }
                    first += count;
                }
                math.cancel();
                return CasePgFlatReducedMass{identity_, std::move(mass), partition_index(free),
                                             std::move(table)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, mass_operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatEigenSpectrum> CasePgFlatEquilibriumAccepted::eigen_spectrum(
    const CasePgFlatEquilibriumIdentity& expected, const CasePgChart& owner,
    core::NumericalGeneration mass_generation, std::uint64_t maximum_mass_entries,
    const numerics::eigen::GeneralizedRequest& request, const pg::PgReferenceLimits& chart_limits,
    const pg::PgReferenceLimits& mass_limits, const pg::PgReferenceLimits& certification_limits,
    core::Workspace& workspace, core::ResourcePlan& plan) const noexcept {
    namespace eig = numerics::eigen;
    using R = pg::ExactRational;
    using pg::detail::reference_binary64;
    constexpr auto eigen_operation = core::Operation::ExtractEigen;
    return core::guard_entry(
        eigen_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatEigenSpectrum> {
            try {
                pg::detail::ReferenceArithmetic math{certification_limits, plan};
                math.cancel();
                if (request.scales.context != identity_.context ||
                    mass_generation == identity_.context.cache.matrix)
                    partition_fail(FailureCode::StaleGeneration);
                if (request.require_physical_coverage)
                    partition_fail(FailureCode::EigenCoverageUnresolved);
                if (!std::holds_alternative<eig::NotRequested>(request.accuracy.backward))
                    partition_fail(FailureCode::Unsupported);
                const auto& sparse = reduced_.center();
                const auto order = sparse.rows();
                if (request.limits.maximum_order < 0 || request.limits.maximum_results < 0 ||
                    !std::cmp_equal(request.scales.metric.components.size(), order))
                    partition_fail(FailureCode::InvalidInput);
                if (order > request.limits.maximum_order || order > request.limits.maximum_results)
                    partition_fail(FailureCode::ResourceExceeded);
                const auto n = static_cast<std::size_t>(order);
                constexpr numerics::linear::UnitDimensions metres{1, 0, 0, 0, 0, 0, 0};
                constexpr numerics::linear::UnitDimensions frequency_squared{0, 0, -2, 0, 0, 0, 0};
                constexpr numerics::linear::UnitDimensions inertia{2, 1, 0, 0, 0, 0, 0};
                if (request.scales.component_units.size() != n ||
                    !std::ranges::all_of(
                        request.scales.component_units,
                        [&](const auto& dimensions) { return dimensions == metres; }) ||
                    request.scales.mass_units != inertia ||
                    request.scales.eigenvalue_units != frequency_squared ||
                    request.accuracy.residual.budget > 1e-10)
                    partition_fail(FailureCode::InvalidInput);
                auto mass =
                    partition_take(reduced_mass(expected, owner, order / 3, maximum_mass_entries,
                                                chart_limits, mass_limits, workspace, plan));
                if (request.precision.input == core::Precision::TwoWord)
                    return eigen_spectrum_two_word(std::move(mass), mass_generation, request,
                                                   certification_limits, plan);
                const auto live = partition_add(mass.upper_kg.size(), partition_mul(5, n));
                math.admit(partition_add(live, pg::detail::reference_live_rationals));
                auto k = partition_take(
                    numerics::DenseReal::zeroed({order, order, order}, plan, eigen_operation));
                auto m = partition_take(
                    numerics::DenseReal::zeroed({order, order, order}, plan, eigen_operation));
                auto scales = partition_take(plan.allocate<R>(order, eigen_operation));
                auto k_errors = partition_take(plan.allocate<R>(order, eigen_operation));
                auto m_errors = partition_take(plan.allocate<R>(order, eigen_operation));
                for (std::size_t i = 0; i < n; ++i) {
                    scales.values()[i] =
                        reference_binary64(math, request.scales.metric.components[i]);
                    if (scales.values()[i].sign() <= 0)
                        partition_fail(FailureCode::InvalidInput);
                }
                const auto m0 = reference_binary64(math, request.scales.mass_scale);
                const auto lambda0 =
                    reference_binary64(math, request.scales.metric.eigenvalue_scale);
                if (m0.sign() <= 0 || lambda0.sign() <= 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto scaled_error = [&](const R& error, std::size_t row, std::size_t col) {
                    return math.mul(error, math.mul(scales.values()[row], scales.values()[col]));
                };
                auto offsets = sparse.column_offsets();
                auto indices = sparse.row_indices();
                auto values = sparse.values();
                auto radii = reduced_.tangent_radii();
                for (std::size_t col = 0; col < n; ++col) {
                    for (auto i = offsets[col]; i < offsets[col + 1]; ++i) {
                        math.visit(1);
                        const auto slot = static_cast<std::size_t>(i);
                        const auto row = static_cast<std::size_t>(indices[slot]);
                        k.values()[col * n + row] = values[slot];
                        auto& sum = k_errors.values()[row];
                        sum = math.add(
                            sum, scaled_error(reference_binary64(math, radii[slot]), row, col));
                    }
                }
                const R zero;
                const pg::detail::PgProjectionComparator comparator{math, zero, 0};
                std::size_t slot = 0;
                for (std::size_t col = 0; col < n / 3; ++col) {
                    for (std::size_t row = 0; row <= col; ++row) {
                        math.visit(1);
                        const auto& exact = mass.upper_kg.values()[slot++];
                        const double center = pg::detail::pg_round_word(comparator, exact);
                        const auto error =
                            math.abs(math.sub(exact, reference_binary64(math, center)));
                        for (std::size_t axis = 0; axis < 3; ++axis) {
                            const auto r = 3 * row + axis, c = 3 * col + axis;
                            m.values()[c * n + r] = m.values()[r * n + c] = center;
                            const auto weighted = scaled_error(error, r, c);
                            auto sums = m_errors.values();
                            sums[r] = math.add(sums[r], weighted);
                            if (r != c)
                                sums[c] = math.add(sums[c], weighted);
                        }
                    }
                }
                const auto maximum = [&](R& candidate, R compared) {
                    if (math.compare(compared, candidate) > 0)
                        candidate = std::move(compared);
                };
                R k_bound, m_bound;
                for (std::size_t i = 0; i < n; ++i) {
                    maximum(k_bound, std::move(k_errors.values()[i]));
                    maximum(m_bound, std::move(m_errors.values()[i]));
                }
                k_bound = math.div(k_bound, math.mul(m0, lambda0));
                m_bound = math.div(m_bound, m0);

                auto mass_context = identity_.context;
                mass_context.cache.matrix = mass_generation;
                auto extracted = eig::symmetric_generalized_spectrum(
                    {k, identity_.context}, {m, mass_context}, request, plan);
                if (!extracted)
                    return std::unexpected(extracted.error().cause);

                auto row_sums = partition_take(plan.allocate<R>(order, eigen_operation));
                R column_max, row_max, element_max, lambda_max;
                const auto basis = extracted->basis().values();
                for (std::size_t col = 0; col < n; ++col) {
                    R column_sum;
                    for (std::size_t row = 0; row < n; ++row) {
                        math.visit(1);
                        const auto z =
                            math.div(math.abs(reference_binary64(math, basis[col * n + row])),
                                     scales.values()[row]);
                        column_sum = math.add(column_sum, z);
                        row_sums.values()[row] = math.add(row_sums.values()[row], z);
                        maximum(element_max, math.copy(z));
                    }
                    maximum(column_max, std::move(column_sum));
                    maximum(
                        lambda_max,
                        math.div(math.abs(reference_binary64(math, extracted->eigenvalues()[col])),
                                 lambda0));
                }
                for (auto& row : row_sums.values())
                    maximum(row_max, std::move(row));

                const auto unresolved_metric = [&](const core::ErrorCertificate& metric) {
                    core::FailureDetails details;
                    details.model = identity_.context.cache.model;
                    details.trial = identity_.context.trial;
                    details.numerical_generation = metric.context().numerical_generation;
                    details.problem = metric.context().observation;
                    return pg::detail::PartitionAbort{
                        {FailureCode::PrecisionUnresolved, eigen_operation, details}};
                };
                const auto qualify = [&](const core::ErrorCertificate& projected, const R& added,
                                         const eig::MetricRequirement& requirement) {
                    const auto* value = std::get_if<core::Achieved>(&projected.assessment());
                    if (!value)
                        throw unresolved_metric(projected);
                    auto total = math.add(reference_binary64(math, value->upper_bound), added);
                    if (math.compare(total, reference_binary64(math, requirement.budget)) > 0)
                        throw unresolved_metric(projected);
                    return total;
                };
                // Apply the matrix error in the same D/m0/lambda0 coordinates as the backend.
                // ||Z^T dM Z||_inf <= ||Z^T||_inf ||dM||_inf ||Z||_inf.
                const auto& metrics = extracted->metrics();
                auto residual =
                    qualify(metrics.residual, math.add(k_bound, math.mul(lambda_max, m_bound)),
                            request.accuracy.residual);
                const auto gram_factor = math.mul(column_max, m_bound);
                auto norm = qualify(metrics.normalization, math.mul(gram_factor, element_max),
                                    request.accuracy.normalization);
                auto gram = qualify(metrics.orthogonality, math.mul(gram_factor, row_max),
                                    request.accuracy.orthogonality);
                if (n != 0 && math.compare(gram, math.constant("1")) >= 0)
                    throw unresolved_metric(metrics.orthogonality);
                math.cancel();
                return CasePgFlatEigenSpectrum{identity_,
                                               std::move(*extracted),
                                               std::move(residual),
                                               {std::move(norm), std::move(gram)},
                                               std::move(mass)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, eigen_operation, error.failure.details});
            }
        });
}

std::size_t CasePgFlatEigenSpectrum::eigenvalue_count() const noexcept {
    if (const auto* binary = std::get_if<numerics::eigen::GeneralizedSpectrum>(&packet_))
        return binary->eigenvalues().size();
    const auto* retained = std::get_if<CasePgFlatTwoWordSpectrum>(&packet_);
    return retained ? static_cast<std::size_t>(retained->eigenvalues.shape().rows) : 0;
}

core::Result<numerics::TwoWordValue>
CasePgFlatEigenSpectrum::eigenvalue(std::size_t column) const noexcept {
    if (column >= eigenvalue_count())
        return std::unexpected(
            core::Failure{FailureCode::InvalidInput, core::Operation::ExtractEigen});
    if (const auto* binary = std::get_if<numerics::eigen::GeneralizedSpectrum>(&packet_))
        return numerics::TwoWordValue{binary->eigenvalues()[column], 0.};
    if (const auto* retained = std::get_if<CasePgFlatTwoWordSpectrum>(&packet_)) {
        const auto* words =
            std::get_if<numerics::TwoWord<double>>(&retained->eigenvalues.storage());
        if (words)
            return numerics::TwoWordValue{words->hi.values()[column], words->lo.values()[column]};
    }
    return std::unexpected(
        core::Failure{FailureCode::PrecisionUnsupported, core::Operation::ExtractEigen});
}

core::Result<CasePgFlatDisplacementSample> CasePgFlatEigenSpectrum::recover_mode_displacement(
    const CasePgFlatEquilibriumIdentity& expected, const CasePgChart& owner,
    const CasePgFlatDisplacement& point, std::size_t column,
    const pg::PgReferenceLimits& chart_limits, const pg::PgReferenceLimits& observation_limits,
    core::Workspace& workspace, core::ResourcePlan& plan) const noexcept {
    constexpr auto eigen_operation = core::Operation::ExtractEigen;
    return core::guard_entry(
        eigen_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatDisplacementSample> {
            try {
                pg::detail::ReferenceArithmetic math{observation_limits, plan};
                math.cancel();
                if (chart_limits.cancellation.stop_requested())
                    partition_fail(FailureCode::Cancelled);
                const auto source = owner.static_source();
                const auto& chart = owner.chart();
                if (!source || !io::detail::same_identity(*source, identity_.source) ||
                    !identity_.same_result(expected) ||
                    partition_take(chart.identity()) != identity_.chart)
                    partition_fail(FailureCode::StaleGeneration);
                const auto columns = eigenvalue_count();
                if (column >= columns)
                    partition_fail(FailureCode::InvalidInput);
                const auto free = chart.free_columns().size();
                const auto order = partition_mul(free, 3);
                const auto* binary = std::get_if<numerics::eigen::GeneralizedSpectrum>(&packet_);
                const auto* two =
                    binary ? nullptr
                           : &std::get<numerics::TwoWord<double>>(
                                 std::get<CasePgFlatTwoWordSpectrum>(packet_).basis.storage());
                const auto& high = binary ? binary->basis() : two->hi;
                const auto shape = high.shape();
                if ((binary && binary->stiffness_context() != identity_.context) ||
                    !std::cmp_equal(shape.rows, order) || !std::cmp_equal(shape.columns, columns) ||
                    shape.leading_dimension < shape.rows)
                    partition_fail(FailureCode::StaleGeneration);
                auto direction = partition_take(plan.allocate<pg::PgCartesianExactPosition>(
                    partition_index(free), eigen_operation));
                math.admit(partition_add(order, pg::detail::reference_live_rationals));
                const auto offset =
                    partition_mul(column, static_cast<std::uint64_t>(shape.leading_dimension));
                for (std::size_t i = 0; i < order; ++i) {
                    math.visit(1);
                    const auto slot = static_cast<std::size_t>(offset) + i;
                    auto value = pg::detail::reference_binary64(math, high.values()[slot]);
                    if (two)
                        value = math.add(
                            value, pg::detail::reference_binary64(math, two->lo.values()[slot]));
                    direction.values()[i / 3][i % 3] = std::move(value);
                }
                auto chart_call = chart_limits;
                math.reserve_nested_rationals(chart_call.algebra, order);
                const auto physical = partition_take(chart.tangent(
                    {identity_.chart, direction.values()}, chart_call, workspace, plan));
                auto observation_call = observation_limits;
                observation_call.maximum_scalar_operations -= math.scalar_operations;
                observation_call.maximum_partition_visits -= math.partition_visits;
                // The point observer has its shell's slice; the remaining original
                // homogeneous columns also occupy storage until this call completes.
                const auto physical_slots = partition_mul(3, physical.size());
                math.reserve_nested_rationals(observation_call.algebra,
                                              partition_add(order, physical_slots));
                auto sample = partition_take(point.recover_direction(
                    owner, {identity_.chart, physical.values()}, observation_call, plan));
                math.charge(sample.work.scalar_operations);
                math.visit(sample.work.partition_visits);
                sample.work = math.info();
                return sample;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, eigen_operation, error.failure.details});
            }
        });
}

core::Result<pg::ExactRational> CasePgFlatEquilibriumAccepted::eigen_residual_upper(
    const CasePgFlatEquilibriumIdentity& expected, const CasePgChart& owner,
    pg::PgSparseChartInput mode, const pg::ExactRational& eigenvalue,
    const CasePgFlatEigenResidualScales& scales, const pg::PgReferenceLimits& chart_limits,
    const pg::PgReferenceLimits& mass_limits, const pg::PgReferenceLimits& residual_limits,
    core::Workspace& workspace, core::ResourcePlan& plan) const noexcept {
    constexpr auto eigen_operation = core::Operation::ExtractEigen;
    return core::guard_entry(
        eigen_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<pg::ExactRational> {
            try {
                pg::detail::ReferenceArithmetic math{residual_limits, plan};
                math.cancel();
                const auto& stiffness = reduced_.center();
                const auto order = partition_mul(3, mode.values.size());
                if (!std::cmp_equal(order, stiffness.rows()) ||
                    stiffness.rows() != stiffness.columns() ||
                    scales.coordinates_metres.size() != mode.values.size() ||
                    scales.mass_kg_metres_squared.sign() <= 0 ||
                    scales.eigenvalue_per_second_squared.sign() <= 0)
                    partition_fail(FailureCode::InvalidInput);
                // Mode, coordinate scales, mass action, center and radius for each row.
                math.admit(
                    partition_add(pg::detail::reference_live_rationals, partition_mul(5, order)));
                const auto component = [](auto data, std::size_t i) -> const pg::ExactRational& {
                    return data[i / 3][i % 3];
                };
                pg::ExactRational mode_inf;
                for (std::size_t i = 0; i < order; ++i) {
                    math.visit(1);
                    const auto& scale = component(scales.coordinates_metres, i);
                    if (scale.sign() <= 0)
                        partition_fail(FailureCode::InvalidInput);
                    auto scaled = math.div(math.abs(component(mode.values, i)), scale);
                    if (math.compare(scaled, mode_inf) > 0)
                        mode_inf = std::move(scaled);
                }
                if (mode_inf.sign() == 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto mass = partition_take(
                    mass_action(expected, owner, mode, chart_limits, mass_limits, workspace, plan));
                math.cancel();
                struct Row {
                    pg::ExactRational center, radius;
                };
                auto residual =
                    partition_take(plan.allocate<Row>(stiffness.rows(), eigen_operation));
                const auto offsets = stiffness.column_offsets();
                const auto indices = stiffness.row_indices();
                const auto centers = stiffness.values();
                const auto radii = reduced_.tangent_radii();
                for (std::size_t column = 0; column < order; ++column) {
                    const auto& value = component(mode.values, column);
                    if (value.sign() == 0)
                        continue;
                    const auto magnitude = math.abs(value);
                    for (auto entry = offsets[column]; entry < offsets[column + 1]; ++entry) {
                        math.visit(1);
                        const auto index = static_cast<std::size_t>(entry);
                        auto& row = residual.values()[static_cast<std::size_t>(indices[index])];
                        const auto center = pg::detail::reference_binary64(math, centers[index]);
                        const auto radius = pg::detail::reference_binary64(math, radii[index]);
                        row.center = math.add(row.center, math.mul(center, value));
                        row.radius = math.add(row.radius, math.mul(radius, magnitude));
                    }
                }
                pg::ExactRational residual_max;
                for (std::size_t i = 0; i < order; ++i) {
                    math.visit(1);
                    const auto& row = residual.values()[i];
                    const auto mv =
                        math.mul(eigenvalue, component(mass.reduced_kg_metres.values(), i));
                    const auto bound = math.add(math.abs(math.sub(row.center, mv)), row.radius);
                    auto scaled = math.mul(bound, component(scales.coordinates_metres, i));
                    if (math.compare(scaled, residual_max) > 0)
                        residual_max = std::move(scaled);
                }
                auto denominator =
                    math.mul(scales.mass_kg_metres_squared, scales.eigenvalue_per_second_squared);
                denominator = math.mul(denominator, mode_inf);
                return math.div(residual_max, denominator);
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, eigen_operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatMassGramErrors> CasePgFlatEquilibriumAccepted::mass_gram_errors(
    const CasePgFlatEquilibriumIdentity& expected, const CasePgChart& owner,
    std::span<const pg::PgSparseChartInput> modes, const pg::ExactRational& mass_scale,
    const pg::PgReferenceLimits& chart_limits, const pg::PgReferenceLimits& mass_limits,
    const pg::PgReferenceLimits& gram_limits, core::Workspace& workspace,
    core::ResourcePlan& plan) const noexcept {
    constexpr auto eigen_operation = core::Operation::ExtractEigen;
    return core::guard_entry(
        eigen_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatMassGramErrors> {
            try {
                pg::detail::ReferenceArithmetic math{gram_limits, plan};
                math.cancel();
                const auto order = reduced_.center().rows();
                if (modes.empty() || std::cmp_greater(modes.size(), order) ||
                    mass_scale.sign() <= 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto free = static_cast<std::uint64_t>(order) / 3;
                for (const auto mode : modes) {
                    math.visit(1);
                    if (mode.identity != identity_.chart)
                        partition_fail(FailureCode::StaleGeneration);
                    if (mode.values.size() != free)
                        partition_fail(FailureCode::InvalidInput);
                }
                // All row sums and one borrowed left mode plus its matching right mass action.
                math.admit(partition_add(
                    pg::detail::reference_live_rationals,
                    partition_add(modes.size(),
                                  partition_mul(2, static_cast<std::uint64_t>(order)))));
                auto row_sums = partition_take(plan.allocate<pg::ExactRational>(
                    partition_index(modes.size()), eigen_operation));
                const auto one = math.constant("1");
                CasePgFlatMassGramErrors errors;
                for (std::size_t col = 0; col < modes.size(); ++col) {
                    math.visit(1);
                    const auto mass = partition_take(mass_action(
                        expected, owner, modes[col], chart_limits, mass_limits, workspace, plan));
                    const auto action = mass.reduced_kg_metres.values();
                    // M is symmetric. Accumulate the same off-diagonal error in both rows.
                    for (std::size_t row = 0; row <= col; ++row) {
                        pg::ExactRational product;
                        for (std::size_t j = 0; j < free; ++j) {
                            math.visit(1);
                            for (std::size_t axis = 0; axis < 3; ++axis)
                                product = math.add(
                                    product, math.mul(modes[row].values[j][axis], action[j][axis]));
                        }
                        auto scaled = math.div(product, mass_scale);
                        if (row == col)
                            scaled = math.sub(scaled, one);
                        const auto error = math.abs(scaled);
                        row_sums.values()[row] = math.add(row_sums.values()[row], error);
                        if (row != col)
                            row_sums.values()[col] = math.add(row_sums.values()[col], error);
                        else if (math.compare(error, errors.normalization) > 0)
                            errors.normalization = math.copy(error);
                    }
                }
                for (const auto& row : row_sums.values()) {
                    math.visit(1);
                    if (math.compare(row, errors.orthogonality) > 0)
                        errors.orthogonality = math.copy(row);
                }
                math.cancel();
                return errors;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, eigen_operation, error.failure.details});
            }
        });
}

core::Result<CasePgVolumeStress> CasePgFlatEquilibriumAccepted::recover_volume_stress(
    const CasePgFlatEquilibriumIdentity& expected, const io::SiCase& source,
    const CasePgChart& owner, const CasePgShellVolume& material, numerics::PatchId shell,
    core::LayerId layer, const pg::PgReferenceVolumePoint& query,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& plan) const noexcept {
    constexpr auto stress_operation = core::Operation::EvaluateStructure;
    return core::guard_entry(
        stress_operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgVolumeStress> {
            try {
                pg::detail::ReferenceArithmetic math{limits, plan};
                math.cancel();
                const auto& chart = owner.chart();
                const auto owner_source = owner.static_source();
                const auto placement = iterate_.placement();
                if (!owner_source || !io::detail::same_identity(*owner_source, identity_.source) ||
                    !identity_.same_result(expected) || placement.identity != identity_.chart ||
                    partition_take(chart.identity()) != identity_.chart)
                    partition_fail(FailureCode::StaleGeneration);
                const auto layout = chart.original().layout();
                const auto match = std::ranges::find_if(layout, [&](const auto& element) {
                    math.visit(1);
                    return element.id == shell;
                });
                if (match == layout.end())
                    partition_fail(FailureCode::InvalidInput);
                if (match->first < 0 || match->count < 0 ||
                    std::cmp_greater(match->first, placement.values.size()) ||
                    std::cmp_greater(match->count, placement.values.size() -
                                                       static_cast<std::size_t>(match->first)))
                    partition_fail(FailureCode::StaleGeneration);
                const auto lookup_visits = math.partition_visits;
                // The bound patch lookup visits the same immutable chart prefix.
                math.visit(lookup_visits);
                const auto bound = partition_take(
                    owner.static_point_patch(shell, lookup_visits, limits.cancellation));
                auto remaining = limits;
                remaining.maximum_partition_visits -= math.partition_visits;
                if (partition_take(bound.patch().info()).identity != match->basis)
                    partition_fail(FailureCode::StaleGeneration);
                const auto coordinates = placement.values.subspan(
                    static_cast<std::size_t>(match->first), static_cast<std::size_t>(match->count));
                auto recovered = partition_take(material.recover_volume_point(
                    source, bound, {match->basis, coordinates}, layer, query, remaining, plan));
                math.charge(recovered.work.scalar_operations);
                math.visit(recovered.work.partition_visits);
                recovered.work = math.info();
                return recovered;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, stress_operation, error.failure.details});
            }
        });
}

core::Result<std::array<std::optional<CasePgFlatObservationComparison>, 6>>
CasePgFlatEquilibriumAccepted::compare_observation(
    const CasePgFlatEquilibriumIdentity& expected, core::ObservationId id,
    CasePgFlatObservationKind kind,
    std::span<const std::optional<CasePgFlatObservationReference>> reference,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<std::array<std::optional<CasePgFlatObservationComparison>, 6>> {
            try {
                pg::detail::ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (!identity_.same_result(expected))
                    partition_fail(FailureCode::StaleGeneration);
                const auto retained = observations();
                auto observation = retained.end();
                for (auto current = retained.begin(); current != retained.end(); ++current) {
                    math.visit(1);
                    if (current->id == id) {
                        observation = current;
                        break;
                    }
                }
                if (observation == retained.end() || observation->kind != kind ||
                    reference.size() != (kind == CasePgFlatObservationKind::Reaction ? 6U : 3U) ||
                    std::ranges::none_of(reference,
                                         [](const auto& value) { return value.has_value(); }))
                    partition_fail(FailureCode::InvalidInput);
                const auto allowances = observation_policy_.observation_limits();
                const auto index = static_cast<std::size_t>(observation - retained.begin());
                if (index >= allowances.size() || allowances[index].id != id ||
                    allowances[index].kind != kind)
                    partition_fail(FailureCode::StaleGeneration);
                // Two endpoints, three reference scalars, one policy scalar and two results.
                math.admit(partition_add(pg::detail::reference_live_rationals,
                                         partition_mul(reference.size(), 8)));
                std::array<std::optional<CasePgFlatObservationComparison>, 6> result;
                for (std::size_t i = 0; i < reference.size(); ++i) {
                    math.visit(1);
                    if (!reference[i])
                        continue;
                    const auto& r = *reference[i];
                    if (r.uncertainty.sign() < 0 || r.fixed_tolerance.sign() < 0)
                        partition_fail(FailureCode::InvalidInput);
                    const auto& measured = observation->values[i];
                    if (math.compare(measured.lower, measured.upper) > 0)
                        partition_fail(FailureCode::PrecisionUnresolved);
                    const auto lo = math.abs(math.sub(measured.lower, r.value));
                    const auto hi = math.abs(math.sub(measured.upper, r.value));
                    auto bound = math.add(math.compare(lo, hi) < 0 ? hi : lo, r.uncertainty);
                    auto policy = math.copy(allowances[index].case_tolerance[i]);
                    const bool within_case = math.compare(bound, policy) <= 0;
                    const bool within_fixed = math.compare(bound, r.fixed_tolerance) <= 0;
                    result[i].emplace(CasePgFlatObservationComparison{
                        std::move(bound), std::move(policy), within_case, within_fixed});
                }
                math.cancel();
                return result;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

namespace {
struct InitialReplay {
    CasePgFlatIterate& seed;
    pg::detail::PgFlatSparseTangent& tangent;
    pg::detail::PgFlatReducedSystem& reduced;
    CasePgFlatReplayAdmission admission;
};

struct CorrectionAttempt {
    ls::Context context;
    pg::detail::PgFlatSparseTangent tangent;
    pg::detail::PgFlatReducedSystem reduced;
    core::Result<pg::detail::PgFlatNewtonCorrection> correction;
};

struct EquilibriumChecks {
    CasePgFlatNewtonPolicy policy;
    CasePgFlatConvergence convergence;
    core::PlannedBuffer<Observation> observations;
};

EquilibriumChecks prepare_checks(const io::SiCase& source, const CasePgChart& owner,
                                 const CasePgFlatEquilibriumLimits& limits,
                                 bool force_reference_available, core::Workspace& workspace,
                                 core::ResourcePlan& plan) {
    const auto& arithmetic = limits.trial.arithmetic;
    auto policy =
        partition_take(prepare_case_pg_flat_newton_policy(source, owner, arithmetic, plan));
    // A relative stopping rule also requires a verified force reference.
    if (!force_reference_available && policy.newton().relative.sign() != 0)
        partition_fail(FailureCode::Unsupported);
    auto convergence =
        partition_take(CasePgFlatConvergence::prepare(source, policy, arithmetic, plan));
    auto prepared = prepare_observations(source, owner, convergence.observation_limits(), limits,
                                         workspace, plan);

    return {std::move(policy), std::move(convergence), std::move(prepared)};
}

core::Result<CasePgFlatEquilibriumOutcome> iterate_equilibrium(
    const io::SiCase& source, const CasePgChart& owner,
    std::span<const CasePgFlatTrialPatch> inputs, const pg::ExactRational& force_reference,
    const CasePgFlatEquilibriumLinear& linear, const CasePgFlatEquilibriumLimits& limits,
    core::Workspace& workspace, core::ResourcePlan& plan, InitialReplay* restart) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatEquilibriumOutcome> {
            try {
                if (linear.seed.time != 0 || force_reference.sign() < 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto admit = [&](bool next = false) {
                    if (!restart)
                        return;
                    const auto allowed = restart->admission.check(restart->admission.state, next);
                    if (!allowed)
                        throw pg::detail::PartitionAbort{allowed.error()};
                };
                admit();
                const auto& arithmetic = limits.trial.arithmetic;
                auto [policy, convergence, prepared] =
                    prepare_checks(source, owner, limits, restart == nullptr, workspace, plan);
                const auto& chart = owner.chart();
                auto reduction_limits = limits.reduction;
                reduction_limits.assembly.cancellation = arithmetic.cancellation;
                reduction_limits.chart_call.cancellation = arithmetic.cancellation;
                reduction_limits.tangent_call.cancellation = arithmetic.cancellation;
                auto current = restart ? std::move(restart->seed)
                                       : partition_take(CasePgFlatIterate::reference(
                                             source, owner, inputs, limits.trial, workspace, plan));
                auto trial_id = linear.seed.trial;
                std::uint64_t attempt_id = 0;
                std::optional<Observations> previous;
                std::optional<core::TrialId> previous_id;
                std::optional<CasePgFlatConvergenceReport> report;
                using Stage = CasePgFlatEquilibriumStage;
                CasePgFlatTangentScratch scratch{plan};
                CasePgFlatStepScratch step_scratch{plan};
                auto stage = Stage::AssembleTangent;
                try {
                    for (std::uint64_t i = 0; i < policy.newton().maximum_iterations; ++i) {
                        stage = Stage::AssembleTangent;
                        if (arithmetic.cancellation.stop_requested())
                            partition_fail(FailureCode::Cancelled);
                        admit(i != 0);
                        const bool restored = restart && i == 0;
                        using Assembly = pg::detail::PgFlatTangentAssembly;
                        bool uncertain_tangent = false;
                        const auto solve_attempt = [&](Assembly mode) {
                            stage = Stage::AssembleTangent;
                            const auto context = linear_context(linear, attempt_id, trial_id);
                            auto pattern =
                                restored ? std::move(restart->tangent)
                                         : partition_take(current.trial().assemble_native_tangent(
                                               limits.maximum_original_stiffness_entries,
                                               arithmetic, plan, mode, &scratch));
                            stage = Stage::ReduceSystem;
                            admit();
                            auto reduced =
                                restored ? std::move(restart->reduced)
                                         : partition_take(pg::detail::PgFlatReducedSystem::prepare(
                                               chart, current.trial().residual(), pattern,
                                               core::NumericalGeneration{partition_add(
                                                   linear.first_rhs_buffer.value(), attempt_id)},
                                               reduction_limits, workspace, plan));
                            admit();
                            stage = Stage::SolveCorrection;
                            const ls::SparseOperator matrix{reduced.center(), context};
                            const ls::Rhs<double> rhs{reduced.projected_rhs(), context,
                                                      core::RhsGeneration{partition_add(
                                                          linear.first_rhs.value(), attempt_id)}};
                            const auto scales =
                                partition_take(policy.scales(policy.chart_identity(), context));
                            const ls::Precision<double> precision{
                                ls::RetainedPrecision{core::NumericalGeneration{
                                    partition_add(linear.first_correction.value(), attempt_id)}},
                                {},
                                linear.evaluator};
                            auto correction = pg::detail::solve_pg_flat_correction(
                                {matrix, reduced.tangent_radii(), rhs, reduced.original_rhs(),
                                 scales},
                                precision,
                                policy.linear_accuracy(linear.residual, linear.backward_error),
                                policy.linear_limits(), arithmetic, plan, &uncertain_tangent);
                            return CorrectionAttempt{context, std::move(pattern),
                                                     std::move(reduced), std::move(correction)};
                        };
                        std::optional<CorrectionAttempt> attempt;
                        attempt.emplace(
                            solve_attempt(i == 0 ? Assembly::Exact : Assembly::BoundedDyadic));
                        // A wide enclosure can dominate a nearly zero row. Retry once on the same
                        // trial with new matrix and buffer generations, without charging another
                        // Newton step.
                        if (i != 0 && uncertain_tangent &&
                            arithmetic.algebra.maximum_value_bits >
                                pg::detail::refined_tangent_bits) {
                            scratch.retire(attempt->tangent);
                            attempt.reset();
                            admit();
                            attempt_id = partition_add(attempt_id, 1);
                            attempt.emplace(solve_attempt(Assembly::RefinedDyadic));
                        }
                        auto& [context, pattern, reduced, result] = *attempt;
                        const auto correction = partition_take(std::move(result));
                        admit();
                        stage = Stage::RecoverObservations;
                        auto physical = recover_observations(owner, current, prepared.values(),
                                                             arithmetic, workspace, plan);
                        const CasePgFlatConvergenceSamples current_sample{
                            policy.source(), policy.chart_identity(), trial_id,
                            physical.views.values()};
                        std::optional<CasePgFlatConvergenceSamples> previous_sample;
                        if (previous) {
                            previous_sample.emplace(policy.source(), policy.chart_identity(),
                                                    *previous_id, previous->views.values());
                        }
                        admit();
                        stage = Stage::EvaluateConvergence;
                        report = partition_take(convergence.evaluate(
                            policy, chart, current.placement(), reduced, force_reference,
                            correction, current_sample,
                            previous_sample ? &*previous_sample : nullptr, arithmetic,
                            limits.trial.constraint_call, workspace, plan));
                        admit();
                        if (report->converged()) {
                            return CasePgFlatEquilibriumPublisher::publish(
                                policy.source(), policy.chart_identity(), context,
                                std::move(current), std::move(physical.values),
                                std::move(convergence), std::move(*report), std::move(pattern),
                                std::move(reduced), plan);
                        }
                        if (i + 1 == policy.newton().maximum_iterations)
                            break;
                        admit();
                        if (!restored)
                            scratch.retire(pattern);
                        stage = Stage::AdvanceCandidate;
                        const auto next_id = core::TrialId{partition_add(trial_id.value(), 1)};
                        using ForceGrid = pg::detail::PgFlatForceGrid;
                        const auto force_grid =
                            attempt_id == i ? ForceGrid::Standard : ForceGrid::Refined;
                        auto next = partition_take(current.advance(
                            source, owner, inputs, reduced, correction, limits.trial, workspace,
                            plan, force_grid, &step_scratch));
                        previous = std::move(physical);
                        previous_id = trial_id;
                        current = std::move(next);
                        trial_id = next_id;
                        attempt_id = partition_add(attempt_id, 1);
                        report.reset();
                    }
                    stage = Stage::IterationLimit;
                    partition_fail(FailureCode::NonlinearUnconverged);
                } catch (const pg::detail::PartitionAbort& error) {
                    return CasePgFlatEquilibriumUnconverged{error.failure, stage, trial_id,
                                                            std::move(current), std::move(report)};
                }
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace

core::Result<CasePgFlatEquilibriumOutcome> solve_case_pg_flat_equilibrium(
    const io::SiCase& source, const CasePgChart& owner,
    std::span<const CasePgFlatTrialPatch> inputs, const pg::ExactRational& force_reference,
    const CasePgFlatEquilibriumLinear& linear, const CasePgFlatEquilibriumLimits& limits,
    core::Workspace& workspace, core::ResourcePlan& plan) noexcept {
    return iterate_equilibrium(source, owner, inputs, force_reference, linear, limits, workspace,
                               plan, nullptr);
}

core::Result<void> CasePgFlatReplay::check_reference(
    const io::SiCase& source, const CasePgRuleBinding& gram, const CasePgFlatReplayLimits& limits,
    const CasePgFlatEquilibriumLimits& equilibrium, core::Workspace& workspace,
    core::ResourcePlan& plan, const io::detail::ReferencedCase* references) & noexcept {
    if (retained_)
        return std::unexpected(
            core::Failure{FailureCode::StaleGeneration, core::Operation::PrepareModel});
    if (auto ready = prepare_reference(source, gram, limits, workspace, plan, references); !ready)
        return ready;
    constexpr auto check = core::Operation::PrepareModel;
    return core::guard_entry(
        check, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<void> {
            try {
                (void)prepare_checks(source, *chart_, equilibrium, false, workspace, plan);
                checked_ = true;
                return {};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, check, error.failure.details});
            }
        });
}

core::Result<CasePgFlatEquilibriumOutcome>
CasePgFlatReplay::solve(const io::SiCase& source, CasePgFlatReplayState&& state,
                        const CasePgFlatEquilibriumLimits& limits, CasePgFlatSystemOrigin origin,
                        CasePgFlatReplayAdmission admission, core::Workspace& workspace,
                        core::ResourcePlan& plan) & noexcept {
    if (!admission.check)
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    const auto& reference = reference_owner();
    if (state.restored_ != (origin == CasePgFlatSystemOrigin::Restored) || !reference.chart_ ||
        !reference.patch_ || !seed_ || &*reference.chart_ != &state.chart ||
        &*reference.patch_ != &state.patch || &*seed_ != &state.seed ||
        state.system().center().rows() == 0)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    const auto linear = flat_replay_linear(source, state);
    if (!linear)
        return std::unexpected(linear.error());
    const std::array inputs{reference.patch_->trial_input()};
    InitialReplay restart{*seed_, state.tangent_, state.system_, admission};
    return iterate_equilibrium(source, *reference.chart_, inputs, {}, *linear, limits, workspace,
                               plan, &restart);
}
} // namespace uvlas::coupling::detail
