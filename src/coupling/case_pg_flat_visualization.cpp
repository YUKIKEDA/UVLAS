#include "case_pg_flat_replay.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
namespace {
namespace out = io::detail;
namespace pg = structure;
using namespace pg::detail;
using R = pg::ExactRational;
using Vector = pg::PgCartesianExactPosition;
using core::FailureCode;
using Side = out::VisualizationLayerSide;
using Field = out::VisualizationTensorField;
using Sym = out::VisualizationSymmetric;
using Matrix = out::VisualizationMatrix;
constexpr auto operation = core::Operation::WriteResults;

template <class T>
auto buffer(std::uint64_t size, ReferenceArithmetic& math) {
    return partition_take(math.plan.allocate<T>(partition_index(size), operation));
}
auto remaining(ReferenceArithmetic& math, std::uint64_t live) {
    auto limits = math.limits;
    limits.maximum_scalar_operations -= math.scalar_operations;
    limits.maximum_partition_visits -= math.partition_visits;
    math.reserve_nested_rationals(limits.algebra, live);
    return limits;
}
void account(ReferenceArithmetic& math, pg::PgReferenceCallInfo info) {
    math.charge(info.scalar_operations);
    math.visit(info.partition_visits);
}
const R& exact(const pg::PgMaterialEnclosure& value) {
    if (value.lower != value.upper)
        partition_fail(FailureCode::PrecisionUnresolved);
    return value.lower;
}
double rounded(const R& value, ReferenceArithmetic& math) {
    const R zero;
    return pg_round_word(PgProjectionComparator{math, zero, 0}, value);
}
double rounded(const pg::PgMaterialEnclosure& value, ReferenceArithmetic& math) {
    const auto result = rounded(value.lower, math);
    if (value.upper != value.lower && std::bit_cast<std::uint64_t>(result) !=
                                          std::bit_cast<std::uint64_t>(rounded(value.upper, math)))
        partition_fail(FailureCode::PrecisionUnresolved);
    return result;
}
R squared_length(const Vector& value, ReferenceArithmetic& math) {
    R sum;
    for (const auto& v : value)
        sum = math.add(sum, math.square(v));
    if (!sum.sign())
        partition_fail(FailureCode::GeometryInvalid);
    return sum;
}
double radical(const R& square, int sign, ReferenceArithmetic& math) {
    return pg_round_word(PgProjectionComparator{math, square, sign}, R{});
}
struct Data {
    std::span<out::VisualizationPoint> points;
    std::span<Sym> green, second, cauchy;
    std::span<Matrix> first;
};
void sample(Data data, std::size_t index, const pg::PgShellPatchPoint& point,
            const pg::PgShellElasticLaw& law, Side side, ReferenceArithmetic& math,
            std::uint64_t live) {
    auto& value = data.points[index];
    const auto& ref = point.reference;
    const auto one = math.constant("1");
    if (ref.g != one)
        partition_fail(FailureCode::Unsupported);
    value.layer_fraction = side == Side::Upper ? 1. : 0.;
    value.reference_thickness_metres = rounded(ref.full_thickness_metres, math);
    const auto f = [&](std::size_t i, std::size_t j) -> const R& {
        return exact(point.deformation_gradient[3 * i + j]);
    };
    const auto scalar = [&](const pg::PgReferenceScalar& x) {
        return math.add(x.rational, x.radical);
    };
    // A material surface normal transforms with cof(F). The two interface
    // traces have the same positive through-thickness orientation.
    Vector normal;
    for (std::size_t i = 0; i < 3; ++i) {
        value.reference_metres[i] = rounded(scalar(ref.position_metres[i]), math);
        value.current_metres[i] = rounded(exact(point.current_position_metres[i]), math);
        value.reference_normal[i] = rounded(scalar(ref.normal[i]), math);
        const auto a = (i + 1) % 3, b = (i + 2) % 3;
        for (std::size_t j = 0; j < 3; ++j) {
            const auto c = (j + 1) % 3, d = (j + 2) % 3;
            auto minor = math.sub(math.mul(f(a, c), f(b, d)), math.mul(f(a, d), f(b, c)));
            normal[i] = math.add(normal[i], math.mul(minor, scalar(ref.normal[j])));
        }
    }
    const auto norm = squared_length(normal, math);
    for (std::size_t i = 0; i < 3; ++i)
        value.current_normal[i] =
            radical(math.div(math.square(normal[i]), norm), normal[i].sign(), math);
    // The prepared flat law has already certified isotropy and zero initial
    // strain. Evaluate directly in world axes, with no material-axis projection.
    std::array<R, 9> identity;
    for (auto i : {0U, 4U, 8U})
        identity[i] = math.copy(one);
    const std::array<pg::PgReferenceScalar, 6> initial;
    const std::array<R, 6> error;
    const auto response = partition_take(pg::enclose_pg_shell_material_point(
        law, {one, initial, error}, pg::PgShellExplicitAxes{identity}, point.deformation_gradient,
        remaining(math, live), math.plan));
    account(math, response.material.work);
    constexpr std::array<std::size_t, 6> order{0, 4, 8, 5, 2, 1};
    for (std::size_t i = 0; i < 9; ++i)
        data.first[index][i] = rounded(response.first_pk_world_pascal[i], math);
    const auto two = math.constant("2");
    for (std::size_t k = 0; k < order.size(); ++k) {
        const auto n = order[k], i = n / 3, j = n % 3;
        R entry;
        for (std::size_t axis = 0; axis < 3; ++axis)
            entry = math.add(entry, math.mul(f(axis, i), f(axis, j)));
        if (i == j)
            entry = math.sub(entry, one);
        data.green[index][k] = rounded(math.div(entry, two), math);
        data.second[index][k] = rounded(response.second_pk_world_pascal[n], math);
        data.cauchy[index][k] = rounded(response.cauchy_world_pascal[n], math);
    }
}
} // namespace
core::Result<out::VisualizationSeries>
CasePgFlatReplay::visualize(const io::SiCase& source, const CasePgFlatEquilibriumAccepted& accepted,
                            const pg::PgReferenceLimits& limits,
                            core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<out::VisualizationSeries> {
            try {
                ReferenceArithmetic math{limits, plan};
                const auto& schema = partition_take(source.source_case()).get();
                const auto& id = accepted.identity();
                const auto& reference = reference_owner();
                if (!reference.chart_ || !reference.patch_ ||
                    !out::same_identity(id.source, partition_take(schema.identity())) ||
                    !out::same_identity(id.source, reference.chart_->source()) ||
                    id.chart != partition_take(reference.chart_->chart().identity()) ||
                    id.context.time != 0)
                    partition_fail(FailureCode::StaleGeneration);
                const auto selection =
                    partition_take(schema.root()).output.record().visualization.record();
                const auto chosen = selection.layers;
                if (!selection.enabled.boolean() || !selection.reference_geometry.boolean() ||
                    !selection.current_geometry.boolean() ||
                    selection.every_steps.unsigned_value() != 1 || !chosen.size())
                    partition_fail(FailureCode::Unsupported);
                const auto input = reference.patch_->trial_input();
                const auto& bound = input.bound;
                const auto& patch = bound.patch();
                const auto position = accepted.iterate().placement();
                if (position.identity != id.chart ||
                    position.values.size() != patch.reference_coordinates().size())
                    partition_fail(FailureCode::StaleGeneration);
                const pg::PgShellPatchState state{partition_take(patch.info()).identity,
                                                  position.values};
                const auto* basis = partition_take(patch.conditioning().reference_basis());
                const auto geometry = partition_take(basis->source());
                const auto layers = partition_take(geometry.partition.layers());
                const auto faces = partition_take(geometry.partition.horizontal_faces());
                const auto count = partition_take(geometry.partition.triangles()).size();
                const auto width = partition_mul(3, count);
                const auto n = partition_mul(2, chosen.size());
                const auto total = partition_mul(n, width);
                // Keep the laws that were qualified and used by this patch's solve.
                const auto& elasticity = input.elasticity;
                const auto& materials = elasticity.materials_;
                if (!out::same_identity(id.source, elasticity.source_) ||
                    state.patch != elasticity.patch_ || materials.layers().size() != layers.size())
                    partition_fail(FailureCode::StaleGeneration);
                const auto live =
                    partition_add(partition_add(partition_add(512, partition_mul(2, layers.size())),
                                                partition_mul(74, materials.law_count())),
                                  partition_add(partition_mul(3, width),
                                                partition_mul(8, position.values.size())));
                math.admit(live);
                auto parts = buffer<out::VisualizationPart>(n, math);
                auto fields = buffer<std::array<Field, 4>>(n, math);
                auto points = buffer<out::VisualizationPoint>(total, math);
                auto green = buffer<Sym>(total, math), second = buffer<Sym>(total, math),
                     cauchy = buffer<Sym>(total, math);
                auto first = buffer<Matrix>(total, math);
                auto triangles = buffer<out::VisualizationTriangle>(count, math);
                auto columns = buffer<Vector>(width, math);
                auto thickness = buffer<double>(width, math);
                for (std::size_t j = 0; j < count; ++j) {
                    math.visit(1);
                    triangles.values()[j] = {3 * j, 3 * j + 1, 3 * j + 2};
                }
                const R zero;
                const auto one = math.constant("1");
                std::size_t ordinal = 0;
                for (std::size_t layer = 0; layer < layers.size(); ++layer) {
                    const auto& owner = layers[layer];
                    bool selected = false;
                    for (core::Index i = 0; std::cmp_less(i, chosen.size()); ++i) {
                        math.visit(1);
                        if (partition_take(chosen.at(i)).unsigned_value() == owner.id.value())
                            selected = true;
                    }
                    const auto law = partition_take(materials.law_for(partition_index(layer)));
                    if (materials.layers()[layer].id != owner.id)
                        partition_fail(FailureCode::StaleGeneration);
                    for (auto side : {Side::Lower, Side::Upper}) {
                        const bool bottom = layer == 0 && side == Side::Lower;
                        const bool top = layer + 1 == layers.size() && side == Side::Upper;
                        if (!selected && !bottom && !top)
                            continue;
                        Data data{};
                        if (selected) {
                            if (ordinal >= parts.size())
                                partition_fail(FailureCode::InvalidInput);
                            const auto take = [&](auto& values) {
                                return values.values().subspan(ordinal * width, width);
                            };
                            data = {take(points), take(green), take(second), take(cauchy),
                                    take(first)};
                            auto& tensors = fields.values()[ordinal];
                            using Measure = out::VisualizationMeasure;
                            constexpr auto world = out::VisualizationBasis::World;
                            constexpr auto all = out::VisualizationContribution::Total;
                            tensors = {Field{Measure::Green, world, all, data.green},
                                       Field{Measure::SecondPk, world, all, data.second},
                                       Field{Measure::FirstPk, world, all, data.first},
                                       Field{Measure::Cauchy, world, all, data.cauchy}};
                            parts.values()[ordinal++] = {
                                {core::ComponentId{bound.shell().value()}, owner.id, side},
                                data.points,
                                triangles.values(),
                                tensors};
                        }
                        for (std::size_t j = 0; j < faces.size(); ++j) {
                            math.visit(1);
                            const auto& face = faces[j];
                            if (face.layer != partition_index(layer) ||
                                (face.side == pg::PgPartitionFaceSide::Lower) !=
                                    (side == Side::Lower))
                                continue;
                            if (face.triangle < 0 || std::cmp_greater_equal(face.triangle, count))
                                partition_fail(FailureCode::StaleGeneration);
                            for (std::size_t vertex = 0; vertex < 3; ++vertex) {
                                const auto index =
                                    3 * static_cast<std::size_t>(face.triangle) + vertex;
                                const pg::PgReferenceHorizontalPoint at{partition_index(j),
                                                                        vertex == 1 ? one : zero,
                                                                        vertex == 2 ? one : zero};
                                const auto point = partition_take(pg::enclose_pg_shell_patch_point(
                                    patch, state, at, remaining(math, live), plan));
                                account(math, point.work);
                                if (point.reference.layer != owner.id)
                                    partition_fail(FailureCode::StaleGeneration);
                                if (selected)
                                    sample(data, index, point, law.get(), side, math, live);
                                if (bottom || top) {
                                    auto& column = columns.values()[index];
                                    for (std::size_t axis = 0; axis < 3; ++axis) {
                                        const auto& x = exact(point.current_position_metres[axis]);
                                        column[axis] =
                                            bottom ? math.copy(x) : math.sub(x, column[axis]);
                                    }
                                    if (top)
                                        thickness.values()[index] =
                                            radical(squared_length(column, math), 1, math);
                                }
                            }
                        }
                    }
                }
                if (ordinal != parts.size())
                    partition_fail(FailureCode::InvalidInput);
                for (std::size_t i = 0; i < points.size(); ++i) {
                    math.visit(1);
                    points.values()[i].current_thickness_metres = thickness.values()[i % width];
                }
                std::ranges::sort(parts.values(), {}, [&](const auto& part) {
                    math.visit(1);
                    return part.key;
                });
                const std::array frames{out::VisualizationFrame{
                    id.context.time, core::AcceptedStateId{0}, 0, parts.values()}};
                return out::encode_visualization_series(
                    frames,
                    {1, parts.size() + 1, points.size(),
                     static_cast<std::size_t>(partition_mul(n, count)),
                     static_cast<std::size_t>(plan.remaining_bytes())},
                    plan, limits.cancellation);
            } catch (const PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}
} // namespace uvlas::coupling::detail
