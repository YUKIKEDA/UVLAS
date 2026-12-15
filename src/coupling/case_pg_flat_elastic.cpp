#include "case_pg_flat_elastic.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_domain.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace s = io::schema;
using core::FailureCode;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;
constexpr auto preparation = core::Operation::PrepareModel;
constexpr auto evaluation = core::Operation::EvaluateStructure;

pg::PgReferenceLimits remaining(const ReferenceArithmetic& math, std::uint64_t held = 0) {
    auto limits = math.limits;
    limits.maximum_scalar_operations -= math.scalar_operations;
    limits.maximum_partition_visits -= math.partition_visits;
    math.reserve_nested_rationals(limits.algebra, held);
    return limits;
}

void account(ReferenceArithmetic& math, pg::PgReferenceCallInfo used) {
    math.charge(used.scalar_operations);
    math.visit(used.partition_visits);
}

template <class Field>
void require_constant(const Field& field) {
    if (!std::holds_alternative<s::ReferenceFieldConstant>(field.record()))
        partition_fail(FailureCode::Unsupported);
}

void verify_layer(const io::SiCase& source, const CasePgShellMaterials& materials,
                  core::Index index, const pg::PgPartitionOwnedLayer& owner,
                  const pg::PgReferenceFrame& frame, std::uint64_t held,
                  ReferenceArithmetic& math) {
    const auto& qualified = materials.layers()[static_cast<std::size_t>(index)];
    if (qualified.id != owner.id || qualified.lower != owner.lower ||
        qualified.upper != owner.upper)
        partition_fail(FailureCode::StaleGeneration);
    const auto layer = partition_take(materials.source_layer(source, index));
    require_constant(layer.initial_green);
    const auto axis = layer.axis.record();
    if (const auto* projected = std::get_if<s::AxisProjected>(&axis)) {
        require_constant(projected->direction);
        require_constant(projected->angle);
    } else {
        require_constant(std::get<s::AxisExplicit>(axis).columns);
    }
    const auto two = math.constant("2");
    const std::array<pg::ExactRational, 3> x{
        {{}, {}, math.div(math.add(owner.lower, owner.upper), two)}};
    const pg::PgReferenceVector origin{};
    const auto one = math.constant("1");
    const CasePgMaterialCoordinates sample{x, origin, origin, one};
    const auto initial = partition_take(
        materials.sample_initial_green(source, index, sample, remaining(math, held), math.plan));
    account(math, initial.work);
    for (std::size_t i = 0; i < initial.mandel.size(); ++i) {
        math.visit(1);
        if (initial.mandel[i].rational.sign() != 0 || initial.mandel[i].radical.sign() != 0 ||
            initial.declared_error[i].sign() != 0)
            partition_fail(FailureCode::Unsupported);
    }
    const auto axes = partition_take(
        materials.sample_axes(source, index, sample, remaining(math, held), math.plan));
    account(math, axes.work);
    if (const auto* projected = std::get_if<CasePgProjectedAxisValue>(&axes.value)) {
        // In the qualified flat frame, every layer has the same world normal.
        const auto tangent_component = [&](std::size_t column) {
            pg::ExactRational result;
            for (std::size_t i = 0; i < 3; ++i)
                result = math.add(result, math.mul(projected->direction[i].rational,
                                                   frame.rotation[3 * i + column]));
            return result;
        };
        if (tangent_component(0).sign() == 0 && tangent_component(1).sign() == 0)
            partition_fail(FailureCode::GeometryInvalid);
    }
}

void require_equal(const pg::detail::PgFlatMoments& lhs, const pg::detail::PgFlatMoments& rhs,
                   ReferenceArithmetic& math) {
    const auto compare = [&](auto a, auto b) {
        if (a.size() != b.size())
            partition_fail(FailureCode::StaleGeneration);
        for (std::size_t i = 0; i < a.size(); ++i) {
            math.visit(1);
            if (a[i] != b[i])
                partition_fail(FailureCode::PrecisionUnresolved);
        }
    };
    compare(lhs.plane(), rhs.plane());
    compare(lhs.depth(), rhs.depth());
}

} // namespace

core::Result<CasePgFlatElastic> CasePgFlatElastic::prepare(const io::SiCase& source,
                                                           const CaseStaticPgPointPatch& bound,
                                                           const CasePgFlatQuadrature& quadrature,
                                                           const pg::PgReferenceLimits& limits,
                                                           core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        preparation, FailureCode::InvalidInput, {}, [&]() -> core::Result<CasePgFlatElastic> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                const auto& typed = partition_take(source.source_case()).get();
                if (!io::detail::same_identity(partition_take(typed.identity()), bound.source()) ||
                    !io::detail::same_identity(quadrature.source(), bound.source()))
                    partition_fail(FailureCode::StaleGeneration);
                const auto main_rule = partition_take(quadrature.primary());
                const auto independent_rule = partition_take(quadrature.independent());
                const auto& basis = *partition_take(bound.patch().conditioning().reference_basis());
                const auto geometry = partition_take(basis.source());
                const auto graph = partition_take(geometry.graph.view());
                if (!graph.height.terms().empty())
                    partition_fail(FailureCode::Unsupported);
                const auto thickness = partition_take(geometry.partition.thickness()).values;
                if (thickness.empty())
                    partition_fail(FailureCode::GeometryInvalid);
                for (const auto& x : thickness) {
                    math.visit(1);
                    if (x != thickness.front())
                        partition_fail(FailureCode::Unsupported);
                }
                const auto frame = partition_take(basis.frame());
                const auto layers = partition_take(geometry.partition.layers());
                auto materials = partition_take(CasePgShellMaterials::prepare(
                    source, bound.shell().value(), remaining(math), memory));
                account(math, materials.call_info());
                if (materials.layers().size() != layers.size())
                    partition_fail(FailureCode::StaleGeneration);
                const auto held =
                    pg::detail::partition_add(pg::detail::partition_mul(layers.size(), 2),
                                              pg::detail::partition_mul(materials.law_count(), 74));
                math.admit(pg::detail::partition_add(pg::detail::reference_live_rationals, held));
                for (std::size_t i = 0; i < layers.size(); ++i) {
                    math.visit(1);
                    const auto ordinal = partition_index(i);
                    verify_layer(source, materials, ordinal, layers[i], frame, held, math);
                    const auto law = partition_take(materials.law_for(ordinal));
                    account(math, partition_take(pg::detail::qualify_pg_flat_isotropic(
                                      law.get(), remaining(math, held), memory)));
                }
                auto continuous = partition_take(
                    pg::detail::PgFlatMoments::prepare(remaining(math, held), memory));
                account(math, continuous.work());
                const auto slots =
                    pg::detail::partition_add(continuous.plane().size(), continuous.depth().size());
                auto primary = partition_take(pg::detail::PgFlatMoments::from_product(
                    main_rule.volume(), remaining(math, pg::detail::partition_add(held, slots)),
                    memory));
                account(math, primary.work());
                auto independent = partition_take(pg::detail::PgFlatMoments::from_product(
                    independent_rule.volume(),
                    remaining(math,
                              pg::detail::partition_add(held, pg::detail::partition_mul(2, slots))),
                    memory));
                account(math, independent.work());
                require_equal(primary, continuous, math);
                require_equal(independent, continuous, math);
                return CasePgFlatElastic{bound.source(),
                                         partition_take(bound.patch().info()).identity,
                                         std::move(materials),
                                         std::move(primary),
                                         std::move(independent),
                                         std::move(continuous),
                                         math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

namespace {
using Moments = pg::detail::PgFlatMoments;
using Gradient = pg::detail::PgFlatVolumeGradient;

pg::PgReferenceLimits check_tangent_domain(const pg::PgPreparedPatch& patch, const Gradient& f,
                                           const pg::PgReferenceLimits& limits,
                                           core::ResourcePlan& memory) {
    ReferenceArithmetic math{limits, memory};
    math.cancel();
    if (partition_take(patch.info()).identity != f.patch)
        partition_fail(FailureCode::StaleGeneration);
    const auto& basis = *partition_take(patch.conditioning().reference_basis());
    const auto geometry = partition_take(basis.source());
    const auto& partition = geometry.partition;
    const auto& volume = pg::detail::reference_at(partition_take(partition.volumes()), f.volume);
    const auto& triangle =
        pg::detail::reference_at(partition_take(partition.triangles()), volume.triangle);
    const auto& layer = pg::detail::reference_at(partition_take(partition.layers()), volume.layer);
    if (volume.triangle != f.triangle || layer.id != f.layer)
        partition_fail(FailureCode::StaleGeneration);
    const auto graph = partition_take(geometry.graph.view());
    const auto frame = partition_take(basis.frame());
    const auto thickness = partition_take(partition.thickness()).values;
    if (thickness.empty())
        partition_fail(FailureCode::GeometryInvalid);
    math.admit();
    const auto half = math.div(thickness.front(), math.constant("2"));
    const auto section = math.mul(math.mul(math.square(frame.length_metres), graph.width), half);
    const auto physical =
        math.mul(math.mul(section, triangle.twice_area), math.sub(layer.upper, layer.lower));
    if (physical != f.jacobian_cubic_metres || physical.sign() <= 0)
        partition_fail(FailureCode::StaleGeneration);
    return remaining(math);
}

template <class Result, class Call>
core::Result<Result> with_volume(pg::PgPreparedPatchIdentity patch,
                                 const CasePgShellMaterials& materials, const Moments& independent,
                                 const Moments& continuous, const Gradient& placement,
                                 const pg::PgReferenceLimits& limits, core::ResourcePlan& memory,
                                 const Call& evaluate) noexcept {
    return core::guard_entry(
        evaluation, FailureCode::InvalidInput, {}, [&]() -> core::Result<Result> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (placement.patch != patch)
                    partition_fail(FailureCode::StaleGeneration);
                const auto layers = materials.layers();
                for (std::size_t i = 0; i < layers.size(); ++i) {
                    math.visit(1);
                    if (layers[i].id != placement.layer)
                        continue;
                    const auto material = partition_take(materials.law_for(partition_index(i)));
                    const auto held = pg::detail::partition_add(
                        pg::detail::partition_mul(materials.law_count(), 74),
                        pg::detail::partition_add(
                            independent.plane().size() + independent.depth().size(),
                            continuous.plane().size() + continuous.depth().size()));
                    auto result = partition_take(evaluate(material.get(), remaining(math, held)));
                    account(math, result.work);
                    result.work = math.info();
                    return result;
                }
                partition_fail(FailureCode::StaleGeneration);
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}
} // namespace

core::Result<pg::detail::PgFlatElasticWork> CasePgFlatElastic::volume_work(
    const Gradient& placement, const Gradient& probe, const Gradient* tangent_direction,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& memory) const noexcept {
    return with_volume<pg::detail::PgFlatElasticWork>(
        patch_, materials_, independent_, continuous_, placement, limits, memory,
        [&](const pg::PgShellElasticLaw& material, const pg::PgReferenceLimits& left) {
            return pg::detail::integrate_pg_flat_elastic_work(primary_, material, placement, probe,
                                                              tangent_direction, left, memory);
        });
}

core::Result<pg::detail::PgFlatOriginalElasticVolumeAction>
CasePgFlatElastic::volume_actions(const CaseStaticPgPointPatch& bound, const Gradient& placement,
                                  const Gradient* tangent_direction,
                                  const pg::PgReferenceLimits& limits, core::ResourcePlan& memory,
                                  pg::detail::PgFlatActionScratch* action_scratch,
                                  pg::detail::PgFlatForceGrid grid) const noexcept {
    if (limits.cancellation.stop_requested())
        return std::unexpected(core::Failure{FailureCode::Cancelled, evaluation});
    if (!io::detail::same_identity(source_, bound.source()))
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, evaluation});
    return with_volume<pg::detail::PgFlatOriginalElasticVolumeAction>(
        patch_, materials_, independent_, continuous_, placement, limits, memory,
        [&](const pg::PgShellElasticLaw& material, const pg::PgReferenceLimits& left) {
            return pg::detail::integrate_pg_flat_original_elastic_action(
                bound.patch(), primary_, material, placement, tangent_direction, left, memory,
                action_scratch, grid);
        });
}
core::Result<pg::detail::PgFlatTangentMoments> CasePgFlatElastic::volume_tangent_moments(
    const CaseStaticPgPointPatch& bound, const Gradient& placement,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& memory,
    pg::detail::PgFlatTangentAssembly mode,
    pg::detail::PgFlatNativeTangentWorkspace* workspace) const noexcept {
    if (limits.cancellation.stop_requested())
        return std::unexpected(core::Failure{FailureCode::Cancelled, evaluation});
    if (!io::detail::same_identity(source_, bound.source()))
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, evaluation});
    return with_volume<pg::detail::PgFlatTangentMoments>(
        patch_, materials_, independent_, continuous_, placement, limits, memory,
        [&](const pg::PgShellElasticLaw& material, const pg::PgReferenceLimits& left) {
            const auto checked = check_tangent_domain(bound.patch(), placement, left, memory);
            auto table = partition_take(pg::detail::PgFlatTangentMoments::prepare(
                primary_, material, placement, checked, memory, mode, workspace));
            table.work.scalar_operations +=
                left.maximum_scalar_operations - checked.maximum_scalar_operations;
            table.work.partition_visits +=
                left.maximum_partition_visits - checked.maximum_partition_visits;
            return core::Result<pg::detail::PgFlatTangentMoments>{std::move(table)};
        });
}
core::Result<pg::detail::PgFlatElasticEnergyCoefficients>
CasePgFlatElastic::volume_energy_coefficients(
    const CaseStaticPgPointPatch& bound, const Gradient& placement, const Gradient& direction,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& memory,
    pg::detail::PgFlatEnergyScratch* reuse) const noexcept {
    if (limits.cancellation.stop_requested())
        return std::unexpected(core::Failure{FailureCode::Cancelled, evaluation});
    if (!io::detail::same_identity(source_, bound.source()))
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, evaluation});
    const auto info = bound.patch().info();
    if (!info)
        return std::unexpected(info.error());
    if (info->identity != patch_)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, evaluation});
    return with_volume<pg::detail::PgFlatElasticEnergyCoefficients>(
        patch_, materials_, independent_, continuous_, placement, limits, memory,
        [&](const pg::PgShellElasticLaw& material, const pg::PgReferenceLimits& left) {
            return pg::detail::integrate_pg_flat_elastic_energy_coefficients(
                primary_, material, placement, direction, left, memory, reuse);
        });
}

core::Result<pg::detail::PgFlatOriginalMassAction> CasePgFlatElastic::mass_action(
    const CaseStaticPgPointPatch& bound, const pg::PgShellPatchDirection& direction,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& memory) const noexcept {
    return core::guard_entry(
        evaluation, FailureCode::InvalidInput, {},
        [&]() -> core::Result<pg::detail::PgFlatOriginalMassAction> {
            try {
                using pg::detail::partition_add;
                using pg::detail::partition_mul;
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                const auto& patch = bound.patch();
                if (!io::detail::same_identity(source_, bound.source()) ||
                    partition_take(patch.info()).identity != patch_)
                    partition_fail(FailureCode::StaleGeneration);
                const auto held_material =
                    partition_add(partition_mul(materials_.law_count(), 74),
                                  partition_mul(materials_.layers().size(), 2));
                const auto held_other_rules =
                    partition_add(independent_.plane().size() + independent_.depth().size(),
                                  continuous_.plane().size() + continuous_.depth().size());
                const auto held = partition_add(held_material, held_other_rules);
                const auto rule_slots = primary_.plane().size() + primary_.depth().size();
                const auto field = partition_take(pg::detail::PgFlatPlacement::prepare_direction(
                    patch, direction, remaining(math, partition_add(held, rule_slots)), memory));
                account(math, field.work());
                const auto& basis = *partition_take(patch.conditioning().reference_basis());
                const auto geometry = partition_take(basis.source());
                const auto volumes = partition_take(geometry.partition.volumes());
                const auto layers = partition_take(geometry.partition.layers());
                const auto count = patch.reference_coordinates().size();
                const auto output_slots = partition_add(partition_mul(count, 3), 1);
                const auto direction_slots = partition_mul(direction.coefficients_metres.size(), 3);
                const auto volume_held =
                    partition_add(partition_add(held, output_slots), direction_slots);
                const auto aggregate_held = partition_add(
                    partition_add(partition_add(volume_held, rule_slots), field.rational_slots()),
                    output_slots);
                math.admit(partition_add(aggregate_held, pg::detail::reference_live_rationals));
                auto action = partition_take(memory.allocate<pg::PgCartesianExactPosition>(
                    partition_index(count), evaluation));
                pg::ExactRational mass;
                pg::detail::PgFlatMassScratch scratch{memory};
                for (std::size_t i = 0; i < volumes.size(); ++i) {
                    math.visit(1);
                    const auto ordinal = volumes[i].layer;
                    const auto& layer = pg::detail::reference_at(layers, ordinal);
                    const auto& law = partition_take(materials_.law_for(ordinal)).get();
                    const auto volume = partition_take(
                        field.mass_volume(patch, partition_index(i), layer.id, law.density_kg_m3(),
                                          primary_, remaining(math, volume_held), scratch));
                    account(math, volume.work);
                    mass = math.add(mass, volume.mass_kg);
                    for (std::size_t j = 0; j < count; ++j) {
                        math.visit(1);
                        for (unsigned axis = 0; axis < 3; ++axis) {
                            const auto& component = volume.action_kg_metres.values()[j][axis];
                            if (component.sign() != 0)
                                action.values()[j][axis] =
                                    math.add(action.values()[j][axis], component);
                        }
                    }
                }
                math.cancel();
                return pg::detail::PgFlatOriginalMassAction{patch_, std::move(mass),
                                                            std::move(action), math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace uvlas::coupling::detail
