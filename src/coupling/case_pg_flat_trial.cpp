#include "case_pg_flat_trial.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_flat_orientation.hpp"
#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
using core::FailureCode;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;
constexpr auto operation = core::Operation::AdvanceTrial;
constexpr std::uint64_t components = 3;

template <class T>
core::PlannedBuffer<T> allocate(core::ResourcePlan& plan, std::uint64_t count) {
    return partition_take(plan.allocate<T>(partition_index(count), operation));
}

pg::PgReferenceLimits remaining(ReferenceArithmetic& arithmetic, std::uint64_t live) {
    auto limits = arithmetic.limits;
    limits.maximum_scalar_operations -= arithmetic.scalar_operations;
    limits.maximum_partition_visits -= arithmetic.partition_visits;
    arithmetic.reserve_nested_rationals(limits.algebra, live);
    return limits;
}

void admit(ReferenceArithmetic& math, std::uint64_t live) {
    math.leaf_limits = math.limits.algebra;
    math.admit(partition_add(pg::detail::reference_live_rationals, live));
}

void account(ReferenceArithmetic& arithmetic, pg::PgReferenceCallInfo work) {
    arithmetic.charge(work.scalar_operations);
    arithmetic.visit(work.partition_visits);
}

std::uint64_t volume_count(const pg::PgPreparedPatch& patch) {
    const auto* basis = partition_take(patch.conditioning().reference_basis());
    const auto source = partition_take(basis->source());
    return partition_take(source.partition.volumes()).size();
}

template <class T>
std::span<T> select(std::span<T> native, const pg::PgConstraintPatchLayout& layout) {
    if (layout.first < 0 || layout.count < 0 || !std::cmp_less_equal(layout.first, native.size()) ||
        !std::cmp_less_equal(layout.count, native.size() - static_cast<std::size_t>(layout.first)))
        partition_fail(FailureCode::InvalidInput);
    return native.subspan(static_cast<std::size_t>(layout.first),
                          static_cast<std::size_t>(layout.count));
}

std::uint64_t volume_rationals(const pg::detail::PgFlatVolumeGradient& volume) {
    return partition_add(1, partition_mul(9, volume.terms.size()));
}

void check_constraints(const pg::PgSparseChart& chart, pg::PgSparseChartInput placement_metres,
                       const pg::PgReferenceLimits& cap, core::Workspace& workspace,
                       core::ResourcePlan& plan) {
    const auto rows = partition_take(chart.original().residual(
        {chart.original().layout(), placement_metres.values}, cap, workspace, plan));
    for (const auto& row : rows.values())
        for (const auto& coordinate : row)
            if (coordinate.sign() != 0)
                partition_fail(FailureCode::InvalidInput);
}
} // namespace

core::Result<CasePgFlatTrial> CasePgFlatTrial::prepare(const CasePgChart& owner,
                                                       std::span<const CasePgFlatTrialPatch> inputs,
                                                       pg::PgSparseChartInput placement_metres,
                                                       const CasePgFlatTrialLimits& limits,
                                                       core::Workspace& workspace,
                                                       core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<CasePgFlatTrial> {
            try {
                ReferenceArithmetic math{limits.arithmetic, plan};
                math.cancel();
                const auto& chart = owner.chart();
                const auto id = partition_take(chart.identity());
                if (placement_metres.identity != id)
                    partition_fail(FailureCode::StaleGeneration);
                const auto layouts = chart.original().layout();
                if (inputs.empty() || owner.patch_count() != inputs.size() ||
                    layouts.size() != inputs.size() ||
                    !std::cmp_equal(partition_take(chart.original().info()).columns,
                                    placement_metres.values.size()))
                    partition_fail(FailureCode::InvalidInput);
                auto constraint_cap = limits.constraint_call;
                constraint_cap.cancellation = limits.arithmetic.cancellation;
                check_constraints(chart, placement_metres, constraint_cap, workspace, plan);

                auto retained = allocate<Patch>(plan, inputs.size());
                auto residual =
                    allocate<pg::PgShellCartesianEnclosure>(plan, placement_metres.values.size());
                const auto coordinates = partition_mul(components, placement_metres.values.size());
                // Trial state, original residual and supplied load bounds are all live.
                const auto base_live = partition_mul(7, coordinates);
                admit(math, base_live);
                std::uint64_t total_volumes = 0;
                std::uint64_t retained_rationals = partition_mul(2, coordinates);
                auto subdivisions = limits.maximum_subdivisions;
                pg::ExactRational energy;
                pg::PgMaterialEnclosure applied_work;
                for (std::size_t p = 0; p < inputs.size(); ++p) {
                    math.visit(1);
                    const auto& input = inputs[p];
                    const auto& layout = layouts[p];
                    if (&input.bound.patch() != partition_take(owner.patch(partition_index(p))) ||
                        layout.id != input.bound.shell() || input.force.shell != layout.id ||
                        input.force.patch != layout.basis ||
                        !io::detail::same_identity(input.force.source, input.bound.source()))
                        partition_fail(FailureCode::StaleGeneration);
                    const auto q = select(placement_metres.values, layout);
                    const auto load = input.force.newtons.values();
                    if (load.size() != q.size())
                        partition_fail(FailureCode::InvalidInput);

                    const auto& patch = input.bound.patch();
                    const auto count = volume_count(patch);
                    total_volumes = partition_add(total_volumes, count);
                    if (total_volumes > limits.maximum_volumes)
                        partition_fail(FailureCode::ResourceExceeded);
                    auto& saved = retained.values()[p];
                    saved.bound.emplace(input.bound);
                    saved.elasticity = &input.elasticity;
                    saved.layout = layout;
                    saved.volumes = allocate<std::optional<Gradient>>(plan, count);
                    const auto placement = partition_take(pg::detail::PgFlatPlacement::prepare(
                        patch, {layout.basis, q},
                        remaining(math, partition_add(base_live, retained_rationals)), plan));
                    account(math, placement.work());
                    // Keep a separate mutable owner for the exact elastic sums of this patch.
                    auto exact_force = allocate<pg::PgCartesianExactPosition>(plan, q.size());
                    for (std::uint64_t k = 0; k < count; ++k) {
                        auto live = partition_add(partition_add(base_live, retained_rationals),
                                                  placement.rational_slots());
                        auto gradient = partition_take(placement.gradient(
                            patch, partition_index(k), remaining(math, live), plan));
                        account(math, gradient.work);
                        const auto slots = volume_rationals(gradient);
                        live = partition_add(live, slots);
                        const auto certificate =
                            partition_take(pg::detail::certify_pg_flat_orientation(
                                gradient.terms.values(), subdivisions, remaining(math, live),
                                plan));
                        account(math, certificate.work);
                        subdivisions -= certificate.subdivisions;
                        const auto action = partition_take(input.elasticity.volume_actions(
                            input.bound, gradient, nullptr, remaining(math, live), plan));
                        account(math, action.work);
                        if (action.original_force.size() != q.size())
                            partition_fail(FailureCode::InvalidInput);
                        admit(math, live);
                        energy = math.add(energy, action.energy_joules);
                        for (std::size_t i = 0; i < q.size(); ++i)
                            for (std::size_t a = 0; a < components; ++a)
                                exact_force.values()[i][a] =
                                    math.add(exact_force.values()[i][a],
                                             action.original_force.values()[i][a]);
                        retained_rationals = partition_add(retained_rationals, slots);
                        saved.volumes.values()[static_cast<std::size_t>(k)].emplace(
                            std::move(gradient));
                    }
                    auto rows = select(residual.values(), layout);
                    for (std::size_t i = 0; i < q.size(); ++i) {
                        for (std::size_t a = 0; a < components; ++a) {
                            const auto& force = load[i][a];
                            if (math.compare(force.lower, force.upper) > 0)
                                partition_fail(FailureCode::InvalidInput);
                            const auto& e = exact_force.values()[i][a];
                            rows[i][a] = {math.sub(e, force.upper), math.sub(e, force.lower)};
                            const auto& x = q[i][a];
                            const bool nonnegative = x.sign() >= 0;
                            applied_work.lower =
                                math.add(applied_work.lower,
                                         math.mul(x, nonnegative ? force.lower : force.upper));
                            applied_work.upper =
                                math.add(applied_work.upper,
                                         math.mul(x, nonnegative ? force.upper : force.lower));
                        }
                    }
                }
                pg::PgMaterialEnclosure potential{math.sub(energy, applied_work.upper),
                                                  math.sub(energy, applied_work.lower)};
                math.cancel();
                return CasePgFlatTrial{id,
                                       std::move(retained),
                                       std::move(residual),
                                       std::move(potential),
                                       retained_rationals,
                                       math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<core::PlannedBuffer<pg::PgCartesianExactPosition>>
CasePgFlatTrial::apply(pg::PgSparseChartInput direction, const pg::PgReferenceLimits& limits,
                       core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<core::PlannedBuffer<pg::PgCartesianExactPosition>> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (patches_.size() == 0 || direction.identity != chart_)
                    partition_fail(FailureCode::StaleGeneration);
                if (direction.values.size() != residual_.size())
                    partition_fail(FailureCode::InvalidInput);
                const auto live = partition_add(
                    retained_rationals_, partition_mul(4 * components, direction.values.size()));
                admit(math, live);
                auto output = allocate<pg::PgCartesianExactPosition>(plan, direction.values.size());
                for (const auto& saved : patches_.values()) {
                    if (!saved.bound || saved.elasticity == nullptr)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto& bound = *saved.bound;
                    const auto& patch = bound.patch();
                    auto rows = select(output.values(), saved.layout);
                    const auto directional_place =
                        partition_take(pg::detail::PgFlatPlacement::prepare_direction(
                            patch, {saved.layout.basis, select(direction.values, saved.layout)},
                            remaining(math, live), plan));
                    account(math, directional_place.work());
                    const auto with_direction =
                        partition_add(live, directional_place.rational_slots());
                    for (const auto& gradient : saved.volumes.values()) {
                        if (!gradient)
                            partition_fail(FailureCode::StaleGeneration);
                        const auto direction_gradient = partition_take(directional_place.gradient(
                            patch, gradient->volume, remaining(math, with_direction), plan));
                        account(math, direction_gradient.work);
                        const auto with_gradient =
                            partition_add(with_direction, volume_rationals(direction_gradient));
                        auto action = partition_take(
                            saved.elasticity->volume_actions(bound, *gradient, &direction_gradient,
                                                             remaining(math, with_gradient), plan));
                        account(math, action.work);
                        const auto& tangent = action.original_tangent_action;
                        if (!tangent || tangent->size() != rows.size())
                            partition_fail(FailureCode::InvalidInput);
                        admit(math, with_gradient);
                        for (std::size_t i = 0; i < rows.size(); ++i)
                            for (std::size_t a = 0; a < components; ++a)
                                rows[i][a] = math.add(rows[i][a], tangent->values()[i][a]);
                    }
                }
                math.cancel();
                return output;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatDirectionalPotential>
CasePgFlatTrial::directional_potential(pg::PgSparseChartInput direction,
                                       const pg::PgReferenceLimits& limits,
                                       core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatDirectionalPotential> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (patches_.size() == 0 || direction.identity != chart_)
                    partition_fail(FailureCode::StaleGeneration);
                if (direction.values.size() != residual_.size())
                    partition_fail(FailureCode::InvalidInput);
                const auto live = partition_add(retained_rationals_,
                                                partition_mul(components, direction.values.size()));
                admit(math, live);
                std::array<pg::PgMaterialEnclosure, 5> coefficients;
                coefficients[0] = {math.copy(potential_.lower), math.copy(potential_.upper)};
                for (std::size_t i = 0; i < direction.values.size(); ++i) {
                    for (std::size_t axis = 0; axis < components; ++axis) {
                        const auto& delta = direction.values[i][axis];
                        const auto& force = residual_.values()[i][axis];
                        const auto positive = delta.sign() >= 0;
                        auto& derivative = coefficients[1];
                        derivative.lower =
                            math.add(derivative.lower,
                                     math.mul(delta, positive ? force.lower : force.upper));
                        derivative.upper =
                            math.add(derivative.upper,
                                     math.mul(delta, positive ? force.upper : force.lower));
                    }
                }
                for (const auto& saved : patches_.values()) {
                    if (!saved.bound || saved.elasticity == nullptr)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto& bound = *saved.bound;
                    const auto& patch = bound.patch();
                    const auto direction_owner =
                        partition_take(pg::detail::PgFlatPlacement::prepare_direction(
                            patch, {saved.layout.basis, select(direction.values, saved.layout)},
                            remaining(math, live), plan));
                    account(math, direction_owner.work());
                    const auto with_direction =
                        partition_add(live, direction_owner.rational_slots());
                    for (const auto& gradient : saved.volumes.values()) {
                        if (!gradient)
                            partition_fail(FailureCode::StaleGeneration);
                        const auto delta = partition_take(direction_owner.gradient(
                            patch, gradient->volume, remaining(math, with_direction), plan));
                        account(math, delta.work);
                        const auto with_gradient =
                            partition_add(with_direction, volume_rationals(delta));
                        const auto terms =
                            partition_take(saved.elasticity->volume_energy_coefficients(
                                bound, *gradient, delta, remaining(math, with_gradient), plan));
                        account(math, terms.work);
                        admit(math, with_gradient);
                        coefficients[2].lower = math.add(coefficients[2].lower, terms.quadratic);
                        coefficients[3].lower = math.add(coefficients[3].lower, terms.cubic);
                        coefficients[4].lower = math.add(coefficients[4].lower, terms.quartic);
                    }
                }
                for (std::size_t power = 2; power < coefficients.size(); ++power)
                    coefficients[power].upper = math.copy(coefficients[power].lower);
                math.cancel();
                return CasePgFlatDirectionalPotential{std::move(coefficients), math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<pg::detail::PgFlatSparseTangent>
CasePgFlatTrial::assemble_native_tangent(std::uint64_t maximum_entries,
                                         const pg::PgReferenceLimits& limits,
                                         core::ResourcePlan& plan) const noexcept {
    using Tangent = pg::detail::PgFlatSparseTangent;
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Tangent> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (patches_.size() == 0)
                    partition_fail(FailureCode::StaleGeneration);
                const auto live =
                    partition_add(retained_rationals_, partition_mul(2, maximum_entries));
                auto tangent = partition_take(Tangent::prepare(
                    chart_, partition_index(residual_.size()), maximum_entries, plan));
                for (const auto& saved : patches_.values()) {
                    if (!saved.bound || saved.elasticity == nullptr)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto& bound = *saved.bound;
                    const auto& patch = bound.patch();
                    const auto order =
                        partition_mul(components, static_cast<std::uint64_t>(saved.layout.count));
                    auto columns = allocate<core::Index>(plan, saved.layout.count);
                    for (std::size_t slot = 0; slot < columns.size(); ++slot) {
                        math.visit(1);
                        columns.values()[slot] = partition_index(slot);
                    }
                    for (const auto& gradient : saved.volumes.values()) {
                        if (!gradient)
                            partition_fail(FailureCode::StaleGeneration);
                        const auto triangle = [&] {
                            auto basis =
                                partition_take(pg::detail::PgFlatOriginalBasisVolume::prepare(
                                    patch, *gradient, columns.values(), remaining(math, live),
                                    plan));
                            account(math, basis.work());
                            auto moments = partition_take(saved.elasticity->volume_tangent_moments(
                                bound, *gradient,
                                remaining(math,
                                          partition_add(live, basis.retained_rational_slots())),
                                plan));
                            account(math, moments.work);
                            // assemble_native already admits the basis and moment owners.
                            return partition_take(moments.assemble_native(
                                basis, maximum_entries, remaining(math, live), plan));
                        }();
                        account(math, triangle.work);
                        if (triangle.patch != saved.layout.basis ||
                            triangle.volume != gradient->volume ||
                            triangle.layer != gradient->layer ||
                            !std::cmp_equal(triangle.native_order, order) ||
                            triangle.scalar_columns != columns.size())
                            partition_fail(FailureCode::StaleGeneration);
                        // append admits its own storage and the input triangle.
                        const auto merged = partition_take(tangent.append(
                            saved.layout.first, saved.layout.count, triangle.entries(),
                            remaining(math, retained_rationals_), plan));
                        account(math, merged);
                    }
                }
                math.cancel();
                return tangent;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
