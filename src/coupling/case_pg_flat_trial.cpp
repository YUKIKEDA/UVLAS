#include "case_pg_flat_trial.hpp"

#include "case_pg_flat_line_search.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_flat_correction.hpp"
#include "structure/pg_flat_orientation.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <cstdint>
#include <functional>
#include <utility>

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

// Isotropic StVK with zero initial strain commutes with reflection in
// the prepared frame's thickness normal. In local axes S=diag(1,1,-1).
enum class ReflectionParity : std::uint8_t { Even, Odd };
using Tensor = pg::detail::PgFlatGradientDual;

Tensor local_tensor(const Tensor& world, const Tensor& rotation, ReferenceArithmetic& math) {
    Tensor intermediate, local;
    for (std::size_t i = 0; i < components; ++i)
        for (std::size_t j = 0; j < components; ++j)
            for (std::size_t k = 0; k < components; ++k) {
                math.charge();
                const auto& entry = world[components * i + k];
                const auto& rotate = rotation[components * k + j];
                if (entry.sign() != 0 && rotate.sign() != 0) {
                    auto& value = intermediate[components * i + j];
                    value = math.add(value, math.mul(entry, rotate));
                }
            }
    for (std::size_t i = 0; i < components; ++i)
        for (std::size_t j = 0; j < components; ++j)
            for (std::size_t k = 0; k < components; ++k) {
                math.charge();
                const auto& rotate = rotation[components * k + i];
                const auto& entry = intermediate[components * k + j];
                if (entry.sign() != 0 && rotate.sign() != 0) {
                    auto& value = local[components * i + j];
                    value = math.add(value, math.mul(rotate, entry));
                }
            }
    return local;
}

bool coefficient_has_parity(const Tensor& a, const Tensor& b, const Tensor& c, std::size_t axis,
                            ReflectionParity parity, ReferenceArithmetic& math) {
    // For a+b*depth+c*depth^2, scalar even means b=-c.
    // Scalar odd means c=0 and b=-2*a.
    for (std::size_t lane = 0; lane < a.size(); ++lane) {
        math.charge();
        const bool change_sign = (lane / components == axis) != (lane % components == axis);
        const bool odd_lane = change_sign != (parity == ReflectionParity::Odd);
        if (odd_lane) {
            if (c[lane].sign() != 0 || a[lane].sign() != -b[lane].sign() ||
                (a[lane].sign() != 0 && math.add(a[lane], a[lane]) != math.neg(b[lane])))
                return false;
        } else if (b[lane].sign() != -c[lane].sign() ||
                   (b[lane].sign() != 0 && b[lane] != math.neg(c[lane]))) {
            return false;
        }
    }
    return true;
}

bool has_thickness_parity(const pg::detail::PgFlatVolumeGradient& gradient, const Tensor& rotation,
                          ReflectionParity parity, ReferenceArithmetic& math) {
    std::size_t axis = components;
    for (std::size_t i = 0; i < components; ++i) {
        math.charge();
        if (rotation[components * i + 2].sign() == 0)
            continue;
        if (axis != components) {
            axis = components;
            break;
        }
        axis = i;
    }
    const auto terms = gradient.terms.values();
    constexpr std::size_t thickness_terms = 3;
    if (terms.empty() || terms.size() % thickness_terms != 0 ||
        gradient.jacobian_cubic_metres.sign() <= 0)
        partition_fail(FailureCode::InvalidInput);
    const auto plane = terms.size() / thickness_terms;
    for (std::size_t p = 0; p < plane; ++p) {
        math.visit(1);
        const auto& a = terms[p];
        const auto& b = terms[p + plane];
        const auto& c = terms[p + 2 * plane];
        if (a.depth != 0 || b.depth != 1 || c.depth != 2 || a.u != b.u || a.u != c.u ||
            a.v != b.v || a.v != c.v)
            partition_fail(FailureCode::InvalidInput);
        const auto matches =
            axis != components
                ? coefficient_has_parity(a.tensor, b.tensor, c.tensor, axis, parity, math)
                : coefficient_has_parity(local_tensor(a.tensor, rotation, math),
                                         local_tensor(b.tensor, rotation, math),
                                         local_tensor(c.tensor, rotation, math), 2, parity, math);
        if (!matches)
            return false;
    }
    return true;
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

void check_discarded_candidate(const CasePgChart& owner,
                               std::span<const CasePgFlatTrialPatch> patches,
                               std::span<const pg::PgCartesianExactPosition> position,
                               std::uint64_t subdivisions, std::uint64_t live,
                               ReferenceArithmetic& math) {
    const auto layout = owner.chart().original().layout();
    pg::detail::PgFlatGradientScratch derivatives{math.plan};
    if (layout.size() != patches.size())
        partition_fail(FailureCode::InvalidInput);
    for (std::size_t p = 0; p < patches.size(); ++p) {
        math.visit(1);
        const auto& patch = patches[p].bound.patch();
        if (&patch != partition_take(owner.patch(partition_index(p))))
            partition_fail(FailureCode::StaleGeneration);
        const auto placement = partition_take(pg::detail::PgFlatPlacement::prepare(
            patch, {layout[p].basis, select(position, layout[p])}, remaining(math, live),
            math.plan));
        account(math, placement.work());
        const auto placed_live = partition_add(live, placement.rational_slots());
        const auto count = volume_count(patch);
        for (std::uint64_t i = 0; i < count; ++i) {
            const auto gradient = partition_take(placement.gradient(
                patch, partition_index(i), remaining(math, placed_live), math.plan, &derivatives));
            account(math, gradient.work);
            const auto result = pg::detail::certify_pg_flat_orientation(
                gradient.terms.values(), subdivisions,
                remaining(math, partition_add(placed_live, volume_rationals(gradient))), math.plan);
            if (!result && (result.error().code == FailureCode::GeometryInvalid ||
                            result.error().code == FailureCode::PrecisionUnresolved))
                return;
            const auto certificate = partition_take(result);
            account(math, certificate.work);
            subdivisions -= certificate.subdivisions;
        }
    }
}
} // namespace

core::Result<CasePgFlatPreparedPatch> CasePgFlatPreparedPatch::prepare(
    const io::SiCase& source, const CasePgChart& chart, numerics::PatchId shell,
    std::uint64_t maximum_patch_visits, const CasePgFlatQuadrature& rules,
    const pg::PgReferenceLimits& elastic_limits, const CasePgLateralTractionAccuracy& accuracy,
    const CasePgLateralTractionLimits& traction_limits, core::ResourcePlan& plan) noexcept {
    auto bound = chart.static_point_patch(shell, maximum_patch_visits, elastic_limits.cancellation);
    if (!bound)
        return std::unexpected(bound.error());
    const auto primary = rules.primary();
    if (!primary)
        return std::unexpected(primary.error());
    auto elastic = CasePgFlatElastic::prepare(source, *bound, rules, elastic_limits, plan);
    if (!elastic)
        return std::unexpected(elastic.error());
    const auto traction =
        CasePgLateralTraction::prepare(source, *bound, primary->lateral(), traction_limits, plan);
    if (!traction)
        return std::unexpected(traction.error());
    auto force = traction->evaluate(*bound, 0, accuracy, traction_limits, plan);
    if (!force)
        return std::unexpected(force.error());
    return CasePgFlatPreparedPatch{*bound, std::move(*elastic), std::move(*force)};
}

core::Result<CasePgFlatPreparedPatch> CasePgFlatPreparedPatch::prepare_unloaded_transient(
    const io::SiCase& source, const CasePgChart& chart, numerics::PatchId shell,
    std::uint64_t maximum_patch_visits, const CasePgFlatQuadrature& rules,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    constexpr auto stage = core::Operation::PrepareModel;
    return core::guard_entry(
        stage, FailureCode::InvalidInput, {}, [&]() -> core::Result<CasePgFlatPreparedPatch> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                const auto& typed = partition_take(source.source_case()).get();
                const auto root = partition_take(typed.root());
                const auto analysis = root.analysis.record();
                const auto* transient = std::get_if<io::schema::AnalysisTransient>(&analysis);
                if (!chart.fixed_transient_ || !transient ||
                    transient->physics.selected() ==
                        decltype(transient->physics.selected())::ItemAerodynamic)
                    partition_fail(FailureCode::Unsupported);
                const auto identity = partition_take(typed.identity());
                if (!io::detail::same_identity(identity, chart.source()) ||
                    !io::detail::same_identity(identity, rules.source()))
                    partition_fail(FailureCode::StaleGeneration);
                const auto model = root.model.record();
                if (transient->loads.size() != 0 || model.beams.size() != 0 ||
                    model.masses.size() != 0)
                    partition_fail(FailureCode::Unsupported);
                for (core::Index p = 0; p < partition_index(model.shells.size()); ++p) {
                    math.visit(1);
                    const auto member = partition_take(model.shells.at(p)).record();
                    if (member.loads.size() != 0)
                        partition_fail(FailureCode::Unsupported);
                    for (core::Index l = 0; l < partition_index(member.layers.size()); ++l) {
                        const auto tensor = partition_take(member.layers.at(l)).record().viscosity;
                        for (core::Index row = 0; row < 6; ++row) {
                            const auto values = partition_take(tensor.at(row));
                            for (core::Index column = 0; column < 6; ++column) {
                                math.visit(1);
                                const auto component = partition_take(values.at(column));
                                const auto recipe =
                                    partition_take(source.quantity(component)).recipe;
                                const auto* decimal = std::get_if<io::SiDecimalView>(&recipe.value);
                                if (decimal ? decimal->sign != 0
                                            : std::get<io::SiRationalView>(recipe.value)
                                                      .numerator.sign != 0)
                                    partition_fail(FailureCode::Unsupported);
                            }
                        }
                    }
                }
                const auto reference = partition_take(
                    chart.shell_reference(shell, maximum_patch_visits, limits.cancellation));
                const auto& patch = reference.patch();
                const CaseStaticPgPointPatch bound{identity, shell, patch};
                auto elastic = partition_take(
                    CasePgFlatElastic::prepare(source, bound, rules, remaining(math, 0), plan));
                account(math, elastic.work());
                const auto columns = reference.columns();
                auto zeros = partition_take(
                    plan.allocate<pg::PgShellCartesianEnclosure>(columns.count, stage));
                math.cancel();
                CasePgLateralTractionForce force{identity, columns.basis, shell, std::move(zeros),
                                                 math.info()};
                return CasePgFlatPreparedPatch{bound, std::move(elastic), std::move(force)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, stage, error.failure.details});
            }
        });
}

core::Result<CasePgFlatTrial>
CasePgFlatTrial::prepare(const CasePgChart& owner, std::span<const CasePgFlatTrialPatch> inputs,
                         pg::PgSparseChartInput placement_metres,
                         const CasePgFlatTrialLimits& limits, core::Workspace& workspace,
                         core::ResourcePlan& plan, pg::detail::PgFlatForceGrid grid,
                         pg::detail::PgFlatActionScratch* scratch) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<CasePgFlatTrial> {
            try {
                ReferenceArithmetic math{limits.arithmetic, plan};
                math.cancel();
                const auto& chart = owner.chart();
                const auto id = partition_take(chart.identity());
                if (scratch) {
                    // Applied work still reads the placement after the force pullback.
                    const auto q = placement_metres.values;
                    const auto overlaps = [q](std::span<const pg::PgCartesianExactPosition> rows) {
                        const std::less<> before;
                        return !rows.empty() && !q.empty() && !before(&rows.back(), q.data()) &&
                               !before(&q.back(), rows.data());
                    };
                    if (&scratch->memory != &plan || overlaps(scratch->raw_force.values()) ||
                        overlaps(scratch->shape_dual.values()))
                        partition_fail(FailureCode::InvalidInput);
                }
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

                pg::detail::PgFlatActionScratch temporary{plan};
                auto& action_scratch = scratch ? *scratch : temporary;
                pg::detail::PgFlatGradientScratch derivatives{plan};
                auto retained = allocate<Patch>(plan, inputs.size());
                auto residual =
                    allocate<pg::PgShellCartesianEnclosure>(plan, placement_metres.values.size());
                auto applied_load =
                    allocate<pg::PgShellCartesianEnclosure>(plan, placement_metres.values.size());
                const auto coordinates = partition_mul(components, placement_metres.values.size());
                // Trial state, original residual and supplied load bounds are all live.
                const auto base_live = partition_mul(7, coordinates);
                admit(math, base_live);
                std::uint64_t total_volumes = 0;
                std::uint64_t retained_rationals = partition_mul(4, coordinates);
                bool reflection_invariant = true;
                auto subdivisions = limits.maximum_subdivisions;
                pg::PgMaterialEnclosure energy;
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
                    const auto* basis = partition_take(patch.conditioning().reference_basis());
                    saved.rotation = &partition_take(basis->frame()).rotation;
                    saved.layout = layout;
                    saved.volumes = allocate<std::optional<Gradient>>(plan, count);
                    const auto placement = partition_take(pg::detail::PgFlatPlacement::prepare(
                        patch, {layout.basis, q},
                        remaining(math, partition_add(base_live, retained_rationals)), plan));
                    account(math, placement.work());
                    auto rows = select(residual.values(), layout);
                    auto saved_load = select(applied_load.values(), layout);
                    for (std::uint64_t k = 0; k < count; ++k) {
                        auto live = partition_add(partition_add(base_live, retained_rationals),
                                                  placement.rational_slots());
                        auto gradient = partition_take(placement.gradient(
                            patch, partition_index(k), remaining(math, live), plan, &derivatives));
                        account(math, gradient.work);
                        const auto slots = volume_rationals(gradient);
                        live = partition_add(live, slots);
                        const auto certificate =
                            partition_take(pg::detail::certify_pg_flat_orientation(
                                gradient.terms.values(), subdivisions, remaining(math, live),
                                plan));
                        account(math, certificate.work);
                        subdivisions -= certificate.subdivisions;
                        auto action = partition_take(input.elasticity.volume_actions(
                            input.bound, gradient, nullptr, remaining(math, live), plan,
                            &action_scratch, grid));
                        account(math, action.work);
                        if (action.original_force.size() != q.size())
                            partition_fail(FailureCode::InvalidInput);
                        admit(math, live);
                        reflection_invariant = reflection_invariant &&
                                               has_thickness_parity(gradient, *saved.rotation,
                                                                    ReflectionParity::Even, math);
                        energy.lower = math.add(energy.lower, action.energy_joules.lower);
                        energy.upper = math.add(energy.upper, action.energy_joules.upper);
                        for (std::size_t i = 0; i < q.size(); ++i)
                            for (std::size_t a = 0; a < components; ++a) {
                                auto& row = rows[i][a];
                                const auto& elastic = action.original_force.values()[i][a];
                                row.lower = math.add(row.lower, elastic.lower);
                                row.upper = math.add(row.upper, elastic.upper);
                            }
                        action_scratch.retired_force = std::move(action.original_force);
                        retained_rationals = partition_add(retained_rationals, slots);
                        saved.volumes.values()[static_cast<std::size_t>(k)].emplace(
                            std::move(gradient));
                    }
                    for (std::size_t i = 0; i < q.size(); ++i) {
                        for (std::size_t a = 0; a < components; ++a) {
                            const auto& force = load[i][a];
                            if (math.compare(force.lower, force.upper) > 0)
                                partition_fail(FailureCode::InvalidInput);
                            saved_load[i][a] = {math.copy(force.lower), math.copy(force.upper)};
                            auto& row = rows[i][a];
                            row = {math.sub(row.lower, force.upper),
                                   math.sub(row.upper, force.lower)};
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
                pg::PgMaterialEnclosure potential{math.sub(energy.lower, applied_work.upper),
                                                  math.sub(energy.upper, applied_work.lower)};
                math.cancel();
                return CasePgFlatTrial{id,
                                       std::move(retained),
                                       std::move(residual),
                                       std::move(applied_load),
                                       std::move(potential),
                                       retained_rationals,
                                       reflection_invariant,
                                       math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<pg::detail::PgFlatResidualZeroProof> CasePgFlatTrial::certify_zero_virtual_work(
    pg::PgSparseChartInput direction, const pg::PgReferenceLimits& limits, core::ResourcePlan& plan,
    bool classify_tangent, pg::detail::PgFlatDirectionScratch& scratch) const noexcept {
    using Parity = pg::detail::PgFlatReflectionParity;
    using Proof = pg::detail::PgFlatResidualZeroProof;
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Proof> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (patches_.size() == 0 || direction.identity != chart_)
                    partition_fail(FailureCode::StaleGeneration);
                if (direction.values.size() != applied_load_.size())
                    partition_fail(FailureCode::InvalidInput);
                if (!reflection_invariant_)
                    return Proof{false, math.info()};
                const auto live = partition_add(retained_rationals_,
                                                partition_mul(components, direction.values.size()));
                admit(math, live);
                const bool zero_load = [&] {
                    pg::ExactRational work;
                    for (std::size_t i = 0; i < direction.values.size(); ++i) {
                        math.visit(1);
                        for (std::size_t a = 0; a < components; ++a) {
                            const auto& step = direction.values[i][a];
                            const auto& force = applied_load_.values()[i][a];
                            if (step.sign() == 0)
                                continue;
                            if (force.lower != force.upper)
                                return false;
                            if (force.lower.sign() != 0)
                                work = math.add(work, math.mul(step, force.lower));
                        }
                    }
                    return work.sign() == 0;
                }();
                if (!classify_tangent && !zero_load)
                    return Proof{false, math.info()};
                bool odd = true, even = classify_tangent;
                pg::detail::PgFlatGradientScratch derivatives{plan};
                for (const auto& saved : patches_.values()) {
                    if (!saved.bound || !saved.rotation)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto& patch = saved.bound->patch();
                    auto placement = partition_take(pg::detail::PgFlatPlacement::prepare_direction(
                        patch, {saved.layout.basis, select(direction.values, saved.layout)},
                        remaining(math, live), plan, &scratch));
                    account(math, placement.work());
                    const auto placed_live = partition_add(live, placement.rational_slots());
                    for (const auto& gradient : saved.volumes.values()) {
                        if (!gradient)
                            partition_fail(FailureCode::StaleGeneration);
                        admit(math, placed_live);
                        if (const auto parity =
                                placement.centered_direction_parity(patch, *gradient, math)) {
                            odd = odd && parity->odd;
                            even = even && parity->even;
                            if (!odd && !even)
                                return Proof{false, math.info()};
                            continue;
                        }
                        const auto probe = partition_take(
                            placement.gradient(patch, gradient->volume,
                                               remaining(math, placed_live), plan, &derivatives));
                        account(math, probe.work);
                        if (probe.jacobian_cubic_metres != gradient->jacobian_cubic_metres)
                            partition_fail(FailureCode::StaleGeneration);
                        admit(math, partition_add(placed_live, volume_rationals(probe)));
                        odd = odd && has_thickness_parity(probe, *saved.rotation,
                                                          ReflectionParity::Odd, math);
                        even = even && has_thickness_parity(probe, *saved.rotation,
                                                            ReflectionParity::Even, math);
                        if (!odd && !even)
                            return Proof{false, math.info()};
                    }
                    partition_take(std::move(placement).recycle_direction(scratch));
                }
                math.cancel();
                return Proof{odd && zero_load, math.info(), odd ? Parity::Odd : Parity::Even};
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
                pg::detail::PgFlatGradientScratch derivatives{plan};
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
                            patch, gradient->volume, remaining(math, with_direction), plan,
                            &derivatives));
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

core::Result<CasePgFlatDirectionalPotential> CasePgFlatTrial::directional_potential(
    pg::PgSparseChartInput direction, const pg::PgReferenceLimits& limits, core::ResourcePlan& plan,
    pg::detail::PgFlatEnergyScratch* scratch) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatDirectionalPotential> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (scratch && &scratch->memory != &plan)
                    partition_fail(FailureCode::InvalidInput);
                if (patches_.size() == 0 || direction.identity != chart_)
                    partition_fail(FailureCode::StaleGeneration);
                if (direction.values.size() != residual_.size())
                    partition_fail(FailureCode::InvalidInput);
                const auto live = partition_add(retained_rationals_,
                                                partition_mul(components, direction.values.size()));
                admit(math, live);
                pg::detail::PgFlatEnergyScratch temporary{plan};
                auto& energy_scratch = scratch ? *scratch : temporary;
                pg::detail::PgFlatGradientScratch derivatives{plan};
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
                            patch, gradient->volume, remaining(math, with_direction), plan,
                            &derivatives));
                        account(math, delta.work);
                        const auto with_gradient =
                            partition_add(with_direction, volume_rationals(delta));
                        const auto terms =
                            partition_take(saved.elasticity->volume_energy_coefficients(
                                bound, *gradient, delta, remaining(math, with_gradient), plan,
                                &energy_scratch));
                        account(math, terms.work);
                        admit(math, with_gradient);
                        const std::array<const pg::PgMaterialEnclosure*, 3> higher{
                            &terms.quadratic, &terms.cubic, &terms.quartic};
                        for (std::size_t k = 0; k < higher.size(); ++k) {
                            auto& sum = coefficients[k + 2];
                            sum.lower = math.add(sum.lower, higher[k]->lower);
                            sum.upper = math.add(sum.upper, higher[k]->upper);
                        }
                    }
                }
                math.cancel();
                return CasePgFlatDirectionalPotential{std::move(coefficients), math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<pg::detail::PgFlatSparseTangent> CasePgFlatTrial::assemble_native_tangent(
    std::uint64_t maximum_entries, const pg::PgReferenceLimits& limits, core::ResourcePlan& plan,
    pg::detail::PgFlatTangentAssembly mode, CasePgFlatTangentScratch* scratch) const noexcept {
    using Tangent = pg::detail::PgFlatSparseTangent;
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Tangent> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (patches_.size() == 0)
                    partition_fail(FailureCode::StaleGeneration);
                if (maximum_entries == 0)
                    partition_fail(FailureCode::ResourceExceeded);
                if (scratch && &scratch->plan_ != &plan)
                    partition_fail(FailureCode::InvalidInput);
                auto tangent = partition_take(Tangent::prepare(
                    chart_, partition_index(residual_.size()), maximum_entries, plan));
                std::uint64_t maximum_triangle = 0;
                for (const auto& saved : patches_.values()) {
                    math.visit(1);
                    if (saved.layout.count <= 0)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto order =
                        partition_mul(components, static_cast<std::uint64_t>(saved.layout.count));
                    maximum_triangle = std::max(maximum_triangle,
                                                partition_mul(order, partition_add(order, 1)) / 2);
                }
                if (maximum_triangle > maximum_entries)
                    partition_fail(FailureCode::ResourceExceeded);
                const bool reuse = scratch && scratch->capacity_ == maximum_triangle &&
                                   scratch->basis_ && scratch->tangent_;
                auto basis_workspace =
                    reuse ? std::move(*scratch->basis_)
                          : partition_take(
                                pg::detail::PgFlatOriginalBasisWorkspace::prepare(limits, plan));
                auto tangent_workspace =
                    reuse ? std::move(*scratch->tangent_)
                          : partition_take(pg::detail::PgFlatNativeTangentWorkspace::prepare(
                                maximum_triangle, limits, plan));
                if (reuse) {
                    scratch->basis_.reset();
                    scratch->tangent_.reset();
                }
                for (const auto& saved : patches_.values()) {
                    if (!saved.bound || saved.elasticity == nullptr || saved.layout.count <= 0)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto& bound = *saved.bound;
                    const auto& patch = bound.patch();
                    const auto count = static_cast<std::uint64_t>(saved.layout.count);
                    const auto order = partition_mul(components, count);
                    auto columns = allocate<core::Index>(plan, count);
                    for (std::size_t slot = 0; slot < columns.size(); ++slot) {
                        math.visit(1);
                        columns.values()[slot] = partition_index(slot);
                    }
                    for (const auto& gradient : saved.volumes.values()) {
                        if (!gradient)
                            partition_fail(FailureCode::StaleGeneration);
                        const auto live =
                            partition_add(retained_rationals_, tangent.retained_rational_slots());
                        auto triangle = [&] {
                            auto basis =
                                partition_take(pg::detail::PgFlatOriginalBasisVolume::prepare(
                                    patch, *gradient, columns.values(), remaining(math, live), plan,
                                    &basis_workspace));
                            account(math, basis.work());
                            auto moments = partition_take(saved.elasticity->volume_tangent_moments(
                                bound, *gradient,
                                remaining(math,
                                          partition_add(live, basis.retained_rational_slots())),
                                plan, mode, &tangent_workspace));
                            account(math, moments.work);
                            // assemble_native already admits the basis and moment owners.
                            auto result = partition_take(moments.assemble_native(
                                basis, maximum_entries, remaining(math, live), plan, mode,
                                &tangent_workspace));
                            partition_take(std::move(moments).recycle_tables(tangent_workspace));
                            partition_take(std::move(basis).recycle(basis_workspace));
                            return result;
                        }();
                        account(math, triangle.work);
                        if (triangle.patch != saved.layout.basis ||
                            triangle.volume != gradient->volume ||
                            triangle.layer != gradient->layer ||
                            !std::cmp_equal(triangle.native_order, order) ||
                            triangle.scalar_columns != columns.size())
                            partition_fail(FailureCode::StaleGeneration);
                        // append admits its own storage and the input triangle.
                        const auto merged = partition_take(
                            tangent.append_owned(saved.layout.first, saved.layout.count, triangle,
                                                 remaining(math, retained_rationals_), plan,
                                                 scratch ? &scratch->matrix_ : nullptr));
                        account(math, merged);
                        partition_take(tangent_workspace.recycle(std::move(triangle)));
                    }
                }
                math.cancel();
                if (scratch) {
                    scratch->basis_.emplace(std::move(basis_workspace));
                    scratch->tangent_.emplace(std::move(tangent_workspace));
                    scratch->capacity_ = maximum_triangle;
                }
                return tangent;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatChartMassAction>
CasePgFlatTrial::original_mass_action(pg::PgSparseChartInput direction,
                                      const pg::PgReferenceLimits& limits,
                                      core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatChartMassAction> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (direction.identity != chart_ || patches_.size() == 0)
                    partition_fail(FailureCode::StaleGeneration);
                if (direction.values.size() != residual_.size())
                    partition_fail(FailureCode::InvalidInput);
                auto output = allocate<pg::PgCartesianExactPosition>(plan, direction.values.size());
                const auto live = partition_add(
                    retained_rationals_, partition_mul(3 * components, direction.values.size()));
                pg::ExactRational mass;
                for (const auto& patch : patches_.values()) {
                    math.visit(1);
                    if (!patch.bound || patch.elasticity == nullptr)
                        partition_fail(FailureCode::StaleGeneration);
                    auto contribution = partition_take(patch.elasticity->mass_action(
                        *patch.bound, {patch.layout.basis, select(direction.values, patch.layout)},
                        remaining(math, live), plan));
                    account(math, contribution.work);
                    auto target = select(output.values(), patch.layout);
                    if (contribution.patch != patch.layout.basis ||
                        target.size() != contribution.action_kg_metres.size())
                        partition_fail(FailureCode::StaleGeneration);
                    admit(math, live);
                    mass = math.add(mass, contribution.mass_kg);
                    std::ranges::move(contribution.action_kg_metres.values(), target.begin());
                }
                math.cancel();
                return CasePgFlatChartMassAction{chart_, std::move(mass), std::move(output),
                                                 math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatIterate>
CasePgFlatIterate::reference(const io::SiCase& source, const CasePgChart& owner,
                             std::span<const CasePgFlatTrialPatch> inputs,
                             const CasePgFlatTrialLimits& limits, core::Workspace& workspace,
                             core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<CasePgFlatIterate> {
            try {
                ReferenceArithmetic math{limits.arithmetic, plan};
                math.cancel();
                const auto& typed = partition_take(source.source_case()).get();
                const auto identity = partition_take(typed.identity());
                const auto analysis = partition_take(typed.root()).analysis.record();
                const auto* statics = std::get_if<io::schema::AnalysisStatic>(&analysis);
                if (!statics ||
                    statics->physics.selected() !=
                        decltype(statics->physics.selected())::ItemStructural ||
                    !std::holds_alternative<io::schema::BranchSeedReference>(
                        statics->branch.record().seed.record()))
                    partition_fail(FailureCode::Unsupported);
                const auto& chart = owner.chart();
                const auto id = partition_take(chart.identity());
                const auto layout = chart.original().layout();
                const auto columns = chart.free_columns();
                if (inputs.empty() || inputs.size() != layout.size())
                    partition_fail(FailureCode::InvalidInput);
                auto values = allocate<pg::PgCartesianExactPosition>(plan, columns.size());
                admit(math, partition_mul(components, columns.size()));
                std::size_t free = 0;
                for (std::size_t p = 0; p < inputs.size(); ++p) {
                    math.visit(1);
                    const auto& patch = inputs[p].bound;
                    if (!io::detail::same_identity(patch.source(), identity) ||
                        &patch.patch() != partition_take(owner.patch(partition_index(p))))
                        partition_fail(FailureCode::StaleGeneration);
                    const auto coordinates = patch.patch().reference_coordinates();
                    const auto& local = layout[p];
                    if (local.first < 0 || !std::cmp_equal(local.count, coordinates.size()))
                        partition_fail(FailureCode::StaleGeneration);
                    while (free < columns.size() && columns[free] - local.first < local.count) {
                        math.visit(1);
                        if (columns[free] < local.first)
                            partition_fail(FailureCode::StaleGeneration);
                        const auto at = static_cast<std::size_t>(columns[free] - local.first);
                        for (std::size_t axis = 0; axis < components; ++axis)
                            values.values()[free][axis] = math.copy(coordinates[at][axis]);
                        ++free;
                    }
                }
                if (free != columns.size())
                    partition_fail(FailureCode::StaleGeneration);
                auto cap = limits.constraint_call;
                cap.cancellation = limits.arithmetic.cancellation;
                auto position =
                    partition_take(chart.lift({id, values.values()}, cap, workspace, plan));
                auto trial = partition_take(CasePgFlatTrial::prepare(
                    owner, inputs, {id, position.values()}, limits, workspace, plan));
                return CasePgFlatIterate{identity, std::move(position), std::move(trial), {}};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<CasePgFlatTrial> CasePgFlatTrial::prepare_candidate(
    const CasePgChart& owner, std::span<const CasePgFlatTrialPatch> inputs,
    pg::PgSparseChartInput placement, const CasePgFlatTrialLimits& limits,
    core::Workspace& workspace, core::ResourcePlan& plan, pg::detail::PgFlatForceGrid grid,
    CasePgFlatStepScratch* scratch) noexcept {
    if (!scratch)
        return prepare(owner, inputs, placement, limits, workspace, plan, grid);

    // The line search owns its coefficients. The direction and its Gram
    // products are no longer live until the next Newton iteration.
    const auto exchange_storage = [&]() noexcept {
        auto& energy = scratch->energy;
        auto& action = scratch->action;
        std::swap(energy.gram, action.green);
        std::swap(energy.projected_gram, action.projected_green);
        std::swap(energy.direction, action.gradient);
        std::swap(energy.products, action.products);
    };
    exchange_storage();
    auto trial = prepare(owner, inputs, placement, limits, workspace, plan, grid, &scratch->action);
    // prepare is noexcept. Return the arrays even on rejection or cancellation.
    exchange_storage();
    return trial;
}

core::Result<CasePgFlatIterate> CasePgFlatIterate::advance(
    const io::SiCase& source, const CasePgChart& owner,
    std::span<const CasePgFlatTrialPatch> inputs, const pg::detail::PgFlatReducedSystem& reduced,
    const pg::detail::PgFlatNewtonCorrection& correction, const CasePgFlatTrialLimits& limits,
    core::Workspace& workspace, core::ResourcePlan& plan, pg::detail::PgFlatForceGrid grid,
    CasePgFlatStepScratch* scratch) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<CasePgFlatIterate> {
            try {
                ReferenceArithmetic math{limits.arithmetic, plan};
                math.cancel();
                const auto& typed = partition_take(source.source_case()).get();
                const auto& chart = owner.chart();
                const auto parent = placement();
                const auto& certificate = correction.solution.certificate();
                const auto& stored = correction.solution.values();
                if (parent.values.empty() ||
                    !io::detail::same_identity(partition_take(typed.identity()), source_) ||
                    partition_take(chart.identity()) != parent.identity ||
                    reduced.chart() != parent.identity ||
                    certificate.rhs_buffer_generation() != reduced.projected_rhs().generation() ||
                    certificate.orientation() !=
                        numerics::linear::LinearSystemOrientation::Original)
                    partition_fail(FailureCode::StaleGeneration);
                const auto free = chart.free_columns().size();
                const auto rhs = reduced.original_rhs();
                if (rhs.size() != partition_mul(components, free) ||
                    !std::cmp_equal(stored.shape().rows, rhs.size()) || stored.shape().columns != 1)
                    partition_fail(FailureCode::InvalidInput);
                const auto live =
                    partition_add(partition_mul(3, rhs.size()),
                                  partition_mul(3 * components, parent.values.size()));
                admit(math, live);
                auto values = allocate<pg::PgCartesianExactPosition>(plan, free);
                pg::PgMaterialEnclosure slope;
                for (std::size_t i = 0; i < free; ++i) {
                    math.visit(1);
                    for (std::size_t axis = 0; axis < components; ++axis) {
                        const auto index = components * i + axis;
                        auto& entry = values.values()[i][axis];
                        entry = pg::detail::pg_flat_correction_entry(stored, index, math);
                        const auto& bound = rhs[index]; // RHS encloses -g.
                        const bool nonnegative = entry.sign() >= 0;
                        slope.lower = math.sub(
                            slope.lower, math.mul(entry, nonnegative ? bound.upper : bound.lower));
                        slope.upper = math.sub(
                            slope.upper, math.mul(entry, nonnegative ? bound.lower : bound.upper));
                    }
                }
                auto cap = limits.constraint_call;
                cap.cancellation = limits.arithmetic.cancellation;
                const auto direction = partition_take(
                    chart.tangent({parent.identity, values.values()}, cap, workspace, plan));
                const auto potential = partition_take(trial_.directional_potential(
                    {parent.identity, direction.values()}, remaining(math, live), plan,
                    scratch ? &scratch->energy : nullptr));
                account(math, potential.work);
                pg::PgReferenceCallInfo search_work{};
                auto search = partition_take(
                    prepare_case_pg_flat_line_search(source, potential.coefficients, slope,
                                                     remaining(math, live), plan, &search_work));
                account(math, search_work);
                auto candidate = allocate<pg::PgCartesianExactPosition>(plan, parent.values.size());
                for (;;) {
                    math.visit(1);
                    auto step = partition_take(search.next(remaining(math, live), plan));
                    account(math, step.work);
                    for (std::size_t i = 0; i < candidate.size(); ++i) {
                        math.visit(1);
                        for (std::size_t axis = 0; axis < components; ++axis)
                            candidate.values()[i][axis] =
                                math.add(parent.values[i][axis],
                                         math.mul(step.step, direction.values()[i][axis]));
                    }
                    if (!step.sufficient_decrease) {
                        check_discarded_candidate(owner, inputs, candidate.values(),
                                                  limits.maximum_subdivisions, live, math);
                        continue;
                    }
                    auto evaluated = CasePgFlatTrial::prepare_candidate(
                        owner, inputs, {parent.identity, candidate.values()}, limits, workspace,
                        plan, grid, scratch);
                    if (!evaluated) {
                        switch (evaluated.error().code) {
                        case FailureCode::GeometryInvalid:
                        case FailureCode::PrecisionUnresolved:
                            continue;
                        default:
                            return std::unexpected(evaluated.error());
                        }
                    }
                    math.cancel();
                    return CasePgFlatIterate{source_, std::move(candidate), std::move(*evaluated),
                                             std::move(step.step)};
                }
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
