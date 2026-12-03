#include "case_pg_flat_newton_policy.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>
#include <cmath>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace ls = numerics::linear;
namespace schema = io::schema;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;

constexpr auto operation = core::Operation::PrepareModel;
constexpr io::SchemaDimension dimensionless{{0, 0, 0, 0}}, metre{{1, 0, 0, 0}},
    newton{{1, 1, -2, 0}}, work{{2, 1, -2, 0}};
constexpr ls::UnitDimensions position_units{1, 0, 0, 0, 0, 0, 0}, force_units{1, 1, -2, 0, 0, 0, 0};

template <class Field>
pg::ExactRational read(const io::SiCase& source, Field field, io::SchemaDimension units,
                       ReferenceArithmetic& math) {
    math.charge();
    const auto recipe = partition_take(source.quantity(field)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(core::FailureCode::InvalidInput);
    auto exact = partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
    if (exact.sign() < 0)
        partition_fail(core::FailureCode::InvalidInput);
    return exact;
}

template <class Field>
std::array<pg::ExactRational, 3> positive_xyz(const io::SiCase& source, Field values,
                                              io::SchemaDimension units,
                                              ReferenceArithmetic& math) {
    if (values.size() != 3)
        partition_fail(core::FailureCode::InvalidInput);
    std::array<pg::ExactRational, 3> result;
    for (core::Index axis = 0; axis < 3; ++axis) {
        auto& value = result[static_cast<std::size_t>(axis)];
        value = read(source, partition_take(values.at(axis)), units, math);
        if (value.sign() <= 0)
            partition_fail(core::FailureCode::InvalidInput);
    }
    return result;
}

double conservative_word(const pg::ExactRational& value, ReferenceArithmetic& math) {
    // The binary64 consumer compares using these actual words. Rounding down
    // keeps both the force-normalized residual and the accuracy budgets strict.
    const pg::ExactRational zero;
    const pg::detail::PgProjectionComparator comparator{math, zero, 0};
    auto word = pg::detail::pg_round_word(comparator, value);
    if (math.compare(value, pg::detail::reference_binary64(math, word)) < 0)
        word = std::nextafter(word, 0.0);
    if (value.sign() > 0 && word <= 0)
        partition_fail(core::FailureCode::PrecisionUnresolved);
    return word;
}

std::optional<CasePgFlatConstraintScales>
read_constraints(const io::SiCase& source, const schema::ScalePhysicalLayoutPolicy& declaration,
                 bool constrained, ReferenceArithmetic& math) {
    const auto policy = declaration.constraint.record();
    if (!constrained && std::holds_alternative<schema::ConstraintScalePolicyNone>(policy))
        return {};
    const auto* physical = std::get_if<schema::ConstraintScalePolicyPhysical>(&policy);
    if (!constrained || physical == nullptr)
        partition_fail(core::FailureCode::Unsupported);
    const auto position = physical->position.record();
    const auto* xyz = std::get_if<schema::ComponentScale3Values>(&position);
    if (xyz == nullptr ||
        !std::holds_alternative<schema::ComponentScale3None>(physical->orientation.record()))
        partition_fail(core::FailureCode::Unsupported);
    auto multiplier = read(source, physical->multiplier_work_scale, work, math);
    if (multiplier.sign() <= 0)
        partition_fail(core::FailureCode::InvalidInput);
    return CasePgFlatConstraintScales{positive_xyz(source, xyz->values, metre, math),
                                      positive_xyz(source, physical->reaction_force, newton, math),
                                      positive_xyz(source, physical->reaction_moment, work, math),
                                      std::move(multiplier)};
}

void bind_scale(const io::SiCase& source, const schema::ScaleUniformComponents& declaration,
                core::Index ordinal, std::span<const pg::PgConstraintPatchLayout> layout,
                std::span<CasePgFlatShellScales> scales, ReferenceArithmetic& math) {
    const auto field = declaration.field.selected();
    const bool position = field == decltype(field)::ItemShellPosition;
    if (!position && field != decltype(field)::ItemForceBalance)
        partition_fail(core::FailureCode::Unsupported);

    const auto bind = [&](std::size_t patch) {
        auto& shell = scales[patch];
        auto& owner = position ? shell.position_declaration : shell.force_declaration;
        if (owner >= 0)
            partition_fail(core::FailureCode::InvalidInput);
        owner = ordinal;
        auto& values = position ? shell.position : shell.force;
        values = positive_xyz(source, declaration.values, position ? metre : newton, math);
    };

    if (declaration.targets.size() == 0) {
        for (std::size_t patch = 0; patch < layout.size(); ++patch) {
            math.visit(1);
            bind(patch);
        }
        return;
    }
    for (core::Index i = 0; std::cmp_less(i, declaration.targets.size()); ++i) {
        const auto target = partition_take(declaration.targets.at(i)).record();
        if (target.kind.selected() != decltype(target.kind.selected())::ItemShell)
            partition_fail(core::FailureCode::Unsupported);
        const auto id = numerics::PatchId{target.id.unsigned_value()};
        const auto patch = std::ranges::find_if(layout, [&](const auto& entry) {
            math.visit(1);
            return entry.id == id;
        });
        if (patch == layout.end())
            partition_fail(core::FailureCode::StaleGeneration);
        bind(static_cast<std::size_t>(patch - layout.begin()));
    }
}

CasePgFlatNewtonLimits newton_policy(const io::SiCase& source, const schema::NewtonPolicy& input,
                                     ReferenceArithmetic& math) {
    auto minimum = read(source, input.minimum_step, dimensionless, math);
    if (minimum.sign() <= 0 || math.compare(minimum, math.constant("1")) > 0)
        partition_fail(core::FailureCode::InvalidInput);
    // The flat static contract applies the N4-05 caps in addition to Case limits.
    return {std::min(input.maximum_iterations.unsigned_value(), std::uint64_t{30}),
            std::min(input.maximum_line_searches.unsigned_value(), std::uint64_t{12}),
            read(source, input.absolute, dimensionless, math),
            read(source, input.relative, dimensionless, math),
            read(source, input.correction, dimensionless, math),
            std::move(minimum),
            partition_take(pg::ExactRational::from_decimal("1e-10", math.leaf_limits, math.plan)),
            partition_take(pg::ExactRational::from_decimal("1e-11", math.leaf_limits, math.plan))};
}

ls::Accuracy linear_accuracy(const io::SiCase& source, const schema::LinearAccuracy& input,
                             ReferenceArithmetic& math) {
    const auto tolerance = [&](auto field) {
        return conservative_word(read(source, field, dimensionless, math), math);
    };
    return {input.norm.selected() == decltype(input.norm.selected())::ItemInfinity
                ? ls::Norm::Infinity
                : ls::Norm::L2,
            tolerance(input.absolute),
            tolerance(input.relative),
            tolerance(input.backward),
            core::ObservationId{0},
            core::ObservationId{0}};
}

ls::Limits linear_limits(const schema::LinearPolicyDirect& input, core::Index order) {
    const auto memory = input.backend_memory.record();
    const auto bytes = memory.maximum_bytes.unsigned_value();
    const ls::BackendMemoryLimit admission =
        memory.admission.selected() == decltype(memory.admission.selected())::ItemEstimate
            ? ls::BackendMemoryLimit{ls::EstimateAdmission{bytes}}
            : ls::BackendMemoryLimit{ls::RequireProvenBound{bytes}};
    return {order, 1, 0, static_cast<unsigned>(input.maximum_refinements.unsigned_value()),
            admission};
}

} // namespace

core::Result<ls::Scales>
CasePgFlatNewtonPolicy::scales(pg::PgSparseChartIdentity chart,
                               const ls::Context& context) const& noexcept {
    if (chart != chart_)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    if (columns_.size() == 0)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    return ls::Scales{unknown_.values(), residual_.values(), unknown_units_.values(),
                      residual_units_.values(), context};
}

ls::Accuracy CasePgFlatNewtonPolicy::linear_accuracy(core::ObservationId residual,
                                                     core::ObservationId backward) const noexcept {
    auto result = accuracy_;
    result.residual_observation = residual;
    result.backward_observation = backward;
    return result;
}

core::Result<CasePgFlatNewtonPolicy>
prepare_case_pg_flat_newton_policy(const io::SiCase& source, const CasePgChart& case_chart,
                                   const pg::PgReferenceLimits& limits,
                                   core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatNewtonPolicy> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.charge();
                const auto& checked = partition_take(source.source_case()).get();
                const auto root = partition_take(checked.root());
                const auto identity = partition_take(checked.identity());
                const auto analysis = root.analysis.record();
                const auto* statics = std::get_if<schema::AnalysisStatic>(&analysis);
                const auto input = root.numerics.record();
                const auto model = root.model.record();
                const auto linear = input.linear.record();
                const auto* direct = std::get_if<schema::LinearPolicyDirect>(&linear);
                const auto precision = input.precision.record().returned.selected();
                if (statics == nullptr ||
                    statics->physics.selected() !=
                        decltype(statics->physics.selected())::ItemStructural ||
                    model.shells.size() == 0 || model.beams.size() != 0 ||
                    model.masses.size() != 0 || model.joints.size() != 0 ||
                    model.aero_surfaces.size() != 0 || direct == nullptr ||
                    direct->backend.selected() !=
                        decltype(direct->backend.selected())::ItemSparseLlt ||
                    precision != decltype(precision)::ItemRetained)
                    partition_fail(core::FailureCode::Unsupported);

                const auto& chart = case_chart.chart();
                const auto chart_id = partition_take(chart.identity());
                const auto layout = chart.original().layout();
                const auto columns = chart.free_columns();
                if (layout.size() != model.shells.size())
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto patch = partition_take(
                    case_chart.static_point_patch(layout.front().id, 1, limits.cancellation));
                if (!io::detail::same_identity(patch.source(), identity))
                    partition_fail(core::FailureCode::StaleGeneration);
                if (columns.empty())
                    partition_fail(core::FailureCode::Unsupported);

                const auto order = partition_index(partition_mul(3, columns.size()));
                const auto patches = partition_index(layout.size());
                math.admit(partition_add(48, partition_mul(6, layout.size())));
                CasePgFlatNewtonPolicy result{
                    identity, chart_id, newton_policy(source, input.newton.record(), math),
                    linear_accuracy(source, direct->accuracy.record(), math),
                    linear_limits(*direct, order)};
                result.shells_ =
                    partition_take(plan.allocate<CasePgFlatShellScales>(patches, operation));
                bool physical = false;
                for (core::Index i = 0; std::cmp_less(i, input.scales.size()); ++i) {
                    math.visit(1);
                    const auto scale = partition_take(input.scales.at(i)).record();
                    if (const auto* uniform = std::get_if<schema::ScaleUniformComponents>(&scale)) {
                        bind_scale(source, *uniform, i, layout, result.shells_.values(), math);
                    } else if (const auto* mixed =
                                   std::get_if<schema::ScalePhysicalLayoutPolicy>(&scale)) {
                        if (physical)
                            partition_fail(core::FailureCode::InvalidInput);
                        physical = true;
                        result.constraints_ = read_constraints(
                            source, *mixed, !chart.original().sources().empty(), math);
                    } else {
                        partition_fail(core::FailureCode::Unsupported);
                    }
                }
                if (!physical)
                    partition_fail(core::FailureCode::Unsupported);
                for (const auto& shell : result.shells_.values()) {
                    math.visit(1);
                    if (shell.position_declaration < 0 || shell.force_declaration < 0)
                        partition_fail(core::FailureCode::InvalidInput);
                }

                result.layout_ =
                    partition_take(plan.allocate<pg::PgConstraintPatchLayout>(patches, operation));
                result.columns_ = partition_take(
                    plan.allocate<core::Index>(partition_index(columns.size()), operation));
                result.unknown_ = partition_take(plan.allocate<double>(order, operation));
                result.residual_ = partition_take(plan.allocate<double>(order, operation));
                result.unknown_units_ =
                    partition_take(plan.allocate<ls::UnitDimensions>(order, operation));
                result.residual_units_ =
                    partition_take(plan.allocate<ls::UnitDimensions>(order, operation));
                std::ranges::copy(layout, result.layout_.values().begin());
                std::ranges::copy(columns, result.columns_.values().begin());
                std::ranges::fill(result.unknown_units_.values(), position_units);
                std::ranges::fill(result.residual_units_.values(), force_units);

                // Chart free indices are increasing original coefficient triples.
                // Each retains the world xyz order within its owning patch block.
                std::size_t i = 0;
                for (std::size_t j = 0; j < layout.size(); ++j) {
                    math.visit(1);
                    const auto& shell = result.shells_.values()[j];
                    std::array<double, 3> positions{}, forces{};
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        positions[axis] = conservative_word(shell.position[axis], math);
                        forces[axis] = conservative_word(shell.force[axis], math);
                    }
                    const auto& block = layout[j];
                    while (i < columns.size() && columns[i] - block.first < block.count) {
                        math.visit(1);
                        if (columns[i] < block.first)
                            partition_fail(core::FailureCode::StaleGeneration);
                        std::ranges::copy(positions,
                                          result.unknown_.values().subspan(3 * i, 3).begin());
                        std::ranges::copy(forces,
                                          result.residual_.values().subspan(3 * i, 3).begin());
                        ++i;
                    }
                }
                if (i != columns.size())
                    partition_fail(core::FailureCode::StaleGeneration);
                math.cancel();
                return result;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace uvlas::coupling::detail
