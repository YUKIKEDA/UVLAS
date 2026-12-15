#include "case_pg_prescribed_pressure.hpp"

#include "case_pg_interval_private.hpp"
#include "case_pg_load_private.hpp"
#include "enclosed_linear_private.hpp"
#include "io/si_case_detail.hpp"
#include "pg_aero_attachment.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace uvlas::coupling::detail {
namespace {
namespace a = aero::detail;
namespace p = a::p1;
namespace s = structure;
using case_pg_intervals::rational;
using enclosed_linear::finite_word;
using enclosed_linear::reject;
using enum core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStep;
constexpr std::size_t axes = 3;
using Vector = std::array<p::Interval, axes>;

template <class T>
T take(core::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}

Vector cross(const Vector& left, const Vector& right, p::Work& work) {
    Vector out;
    for (std::size_t axis = 0; axis < axes; ++axis) {
        const auto next = (axis + 1) % axes, last = (axis + 2) % axes;
        out[axis] = p::subtract(p::multiply(left[next], right[last], work),
                                p::multiply(left[last], right[next], work), work);
    }
    return out;
}

void validate_words(s::PgCartesianWords words, std::size_t size) {
    const auto low_count = words.representation == core::Precision::TwoWord ? size : 0;
    if ((words.representation != core::Precision::Binary64 &&
         words.representation != core::Precision::TwoWord) ||
        words.high.size() != size || words.low.size() != low_count)
        reject(InvalidInput);
}

p::Interval words_at(std::span<const double> high, std::span<const double> low, std::size_t i,
                     p::Work& work) {
    work.step();
    const auto first = finite_word(high[i]);
    return low.empty() ? first : p::add(first, finite_word(low[i]), work);
}

p::Interval enclose(const p::Interval& point, const p::Interval& radius, p::Work& work) {
    return {p::subtract(point, radius, work).lower, p::add(point, radius, work).upper};
}

std::array<Vector, 2> tangents(const s::PgBoundaryTangentReference& reference,
                               s::PgCartesianWords position, p::Work& work) {
    const auto n = reference.column_count();
    const auto coefficients = reference.words();
    const auto radius = finite_word(reference.projection().maximum_derivative_error);
    std::array<Vector, 2> result{};
    for (std::size_t direction = 0; direction < result.size(); ++direction) {
        for (std::size_t col = 0; col < n; ++col) {
            const auto value =
                enclose(words_at(coefficients.high, coefficients.low, direction * n + col, work),
                        radius, work);
            for (std::size_t axis = 0; axis < axes; ++axis) {
                const auto coordinate =
                    words_at(position.high, position.low, axes * col + axis, work);
                auto& component = result[direction][axis];
                component = p::add(component, p::multiply(value, coordinate, work), work);
            }
        }
    }
    return result;
}

s::PgReferenceLimits remaining(const s::detail::ReferenceArithmetic& math) {
    auto caps = math.limits;
    caps.maximum_scalar_operations -= math.scalar_operations;
    caps.maximum_partition_visits -= math.partition_visits;
    return caps;
}

void account(s::detail::ReferenceArithmetic& math, const s::PgReferenceCallInfo& used) {
    math.charge(used.scalar_operations);
    math.visit(used.partition_visits);
}

void scatter(std::span<p::Interval> rows, std::size_t column, const p::Interval& shape,
             const Vector& area, const p::Interval& magnitude, p::Work& work) {
    const auto dual = p::multiply(shape, magnitude, work);
    for (std::size_t axis = 0; axis < axes; ++axis) {
        auto& row = rows[axes * column + axis];
        row = p::add(row, p::multiply(dual, area[axis], work), work);
    }
}

void project(std::span<const p::Interval> sums, std::span<std::optional<a::ScaledEnclosure>> output,
             double error, p::Work& work) {
    a::LocalRootScratch scratch;
    const auto budget = finite_word(error);
    for (std::size_t i = 0; i < sums.size(); ++i) {
        work.step();
        const auto value = a::enclose_p1_value(sums[i], core::Precision::TwoWord, scratch);
        const auto radius = p::scale(finite_word(value.radius()), value.exponent());
        if (p::compare(radius.upper, budget.lower) > 0)
            reject(PrecisionUnresolved);
        output[i].emplace(value);
    }
}
} // namespace

core::Result<CasePgPressureForce> evaluate_case_pg_prescribed_pressure(
    const CasePgMaterialPatch& bound, const PgAeroTrial& trial,
    std::span<const CasePgPressurePoint> rule, std::optional<CasePgPressureDirection> direction,
    const CasePgPressureLimits& limits, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<CasePgPressureForce> {
            try {
                const auto& patch = bound.patch();
                const auto info = take(patch.info());
                const auto startup = take(trial.startup_state());
                const auto stage = take(trial.kinematics());
                if (startup.patch != info.identity ||
                    !io::detail::same_identity(stage.source, bound.source()) ||
                    (direction && direction->patch != info.identity))
                    reject(StaleGeneration);
                p::Work work{0, limits.maximum_interval_steps, limits.reference.cancellation};
                work.step();
                if (!a::p1_environment_supported())
                    reject(PrecisionUnsupported);
                if (rule.empty() || !std::isfinite(limits.force_error_newtons) ||
                    limits.force_error_newtons < 0.)
                    reject(InvalidInput);
                constexpr auto ceiling =
                    static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max());
                if (info.basis.rank > ceiling / axes)
                    reject(ResourceExceeded);
                const auto n = static_cast<std::size_t>(info.basis.rank);
                const auto count = static_cast<core::Index>(axes * n);
                validate_words(startup.position, axes * n);
                if (direction)
                    validate_words(direction->metres, axes * n);
                s::detail::ReferenceArithmetic math{limits.reference, plan};
                auto force = take(plan.allocate<p::Interval>(count, operation));
                auto derivative =
                    take(plan.allocate<p::Interval>(direction ? count : 0, operation));
                const s::PgBoundaryTangentProjection tangent_projection{core::Precision::TwoWord,
                                                                        limits.derivative_error};
                for (const auto& sample : rule) {
                    if (sample.weight.sign() <= 0)
                        reject(InvalidInput);
                    const auto query = std::span{&sample.location, 1};
                    const auto point = std::visit(
                        [](const auto& location) -> s::PgReferencePoint { return location; },
                        sample.location);
                    const auto basis =
                        take(patch.evaluate_reference(std::span{&point, 1}, remaining(math), plan));
                    account(math, basis.call_info);
                    const auto derivative_basis = take(s::PgBoundaryTangentReference::prepare(
                        patch.conditioning(), query, tangent_projection, remaining(math), plan));
                    account(math, derivative_basis.call_info());
                    if (basis.points.size() != 1 || derivative_basis.points().size() != 1 ||
                        basis.column_count != n || basis.columns.size() != n ||
                        derivative_basis.column_count() != n)
                        reject(InvalidInput);
                    const auto physical = tangents(derivative_basis, startup.position, work);
                    const auto area = cross(physical[0], physical[1], work);
                    if (std::ranges::none_of(area, [](const auto& component) {
                            return p::compare(component.lower, {}) > 0 ||
                                   p::compare(component.upper, {}) < 0;
                        }))
                        reject(PrecisionUnresolved);
                    const auto face = derivative_basis.points().front().side;
                    // The chart directions are shared between upper and lower faces.
                    // Lower-face outward reversal cancels the compressive minus sign.
                    const auto pressure = p::multiply(
                        rational(sample.pascals, limits.maximum_rational_bits, work),
                        rational(sample.weight, limits.maximum_rational_bits, work), work);
                    const auto magnitude = face == s::PgBoundaryPositionSide::Lower
                                               ? pressure
                                               : p::negate(pressure, work);
                    Vector variation{};
                    if (direction) {
                        const auto trial_tangents =
                            tangents(derivative_basis, direction->metres, work);
                        const auto first = cross(trial_tangents[0], physical[1], work);
                        const auto second = cross(physical[0], trial_tangents[1], work);
                        for (std::size_t axis = 0; axis < axes; ++axis)
                            variation[axis] = p::add(first[axis], second[axis], work);
                    }
                    const auto bits = limits.maximum_rational_bits;
                    const auto root =
                        p::square_root(rational(basis.points.values().front().g, bits, work), work);
                    for (std::size_t col = 0; col < n; ++col) {
                        const auto& value = basis.columns.values()[col].value;
                        const auto shape = p::add(
                            rational(value.rational, bits, work),
                            p::multiply(rational(value.radical, bits, work), root, work), work);
                        scatter(force.values(), col, shape, area, magnitude, work);
                        if (direction)
                            scatter(derivative.values(), col, shape, variation, magnitude, work);
                    }
                }
                auto values =
                    take(plan.allocate<std::optional<a::ScaledEnclosure>>(count, operation));
                auto variations = take(plan.allocate<std::optional<a::ScaledEnclosure>>(
                    direction ? count : 0, operation));
                project(force.values(), values.values(), limits.force_error_newtons, work);
                project(derivative.values(), variations.values(), limits.force_error_newtons, work);
                return CasePgPressureForce{info.identity, std::move(values), std::move(variations),
                                           math.info(), work.used};
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            }
        });
}
namespace {
struct PressureMoments {
    s::ExactRational weight, u, v;
};

void check_face_rule(const CasePgMaterialPatch& bound, bool upper, const s::ExactRational& pressure,
                     std::span<const CasePgPressurePoint> rule,
                     s::detail::ReferenceArithmetic& math) {
    using namespace s::detail;
    const auto* basis = partition_take(bound.patch().conditioning().reference_basis());
    const auto& mesh = partition_take(basis->source()).partition;
    const auto triangles = partition_take(mesh.triangles());
    const auto layers = partition_take(mesh.layers());
    const auto faces = partition_take(mesh.horizontal_faces());
    if (triangles.empty() || layers.empty() || rule.size() < triangles.size())
        partition_fail(InvalidInput);
    math.visit(triangles.size());
    math.admit(partition_add(reference_live_rationals, partition_mul(3, triangles.size())));
    auto moments = partition_take(
        math.plan.allocate<PressureMoments>(partition_index(triangles.size()), operation));
    const auto one = math.constant("1");
    const auto half = math.div(one, math.constant("2"));
    const auto sixth = math.div(one, math.constant("6"));
    for (const auto& sample : rule) {
        math.visit(1);
        const auto* point = std::get_if<s::PgReferenceHorizontalPoint>(&sample.location);
        if (!point || point->face < 0 || std::cmp_greater_equal(point->face, faces.size()))
            partition_fail(InvalidInput);
        const auto& face = faces[static_cast<std::size_t>(point->face)];
        const auto selected = upper ? face.side == s::PgPartitionFaceSide::Upper &&
                                          std::cmp_equal(face.layer, layers.size() - 1)
                                    : face.side == s::PgPartitionFaceSide::Lower && face.layer == 0;
        if (!selected || face.triangle < 0 ||
            std::cmp_greater_equal(face.triangle, triangles.size()) || sample.weight.sign() <= 0 ||
            point->u.sign() < 0 || point->v.sign() < 0 ||
            math.compare(math.add(point->u, point->v), one) > 0 ||
            math.compare(sample.pascals, pressure) != 0)
            partition_fail(InvalidInput);
        auto& m = moments.values()[static_cast<std::size_t>(face.triangle)];
        m.weight = math.add(m.weight, sample.weight);
        m.u = math.add(m.u, math.mul(sample.weight, point->u));
        m.v = math.add(m.v, math.mul(sample.weight, point->v));
    }
    // Verify coverage and affine moments, without imposing a particular node
    // order or limiting callers to one point per triangle.
    for (const auto& m : moments.values()) {
        math.visit(1);
        if (math.compare(m.weight, half) != 0 || math.compare(m.u, sixth) != 0 ||
            math.compare(m.v, sixth) != 0)
            partition_fail(InvalidInput);
    }
}

void check_pressure_input(const io::SiCase& source, const CasePgMaterialPatch& bound,
                          const case_clock_detail::Grid& clock, const PgAeroTrial& trial,
                          std::span<const CasePgPressurePoint> rule,
                          s::detail::ReferenceArithmetic& math) {
    using namespace s::detail;
    namespace schema = io::schema;
    const auto& instant = case_pg_load_detail::startup_time(source, bound, clock, trial, math);
    const auto root = partition_take(partition_take(source.source_case()).get().root());
    const auto model = root.model.record();
    const auto mode = root.analysis.record();
    const auto* transient = std::get_if<schema::AnalysisTransient>(&mode);
    if (!transient || model.shells.size() != 1)
        partition_fail(Unsupported);
    const auto member = partition_take(model.shells.at(0)).record();
    if (member.id.unsigned_value() != bound.shell().value())
        partition_fail(StaleGeneration);
    const auto geometry = member.geometry.unsigned_value();
    bool pg = false;
    for (std::size_t i = 0; i < model.geometry.size(); ++i) {
        math.visit(1);
        const auto item = partition_take(model.geometry.at(partition_index(i))).record();
        if (const auto* graph = std::get_if<schema::GeometryPg>(&item);
            graph && graph->id.unsigned_value() == geometry) {
            pg = true;
            break;
        }
    }
    if (!pg)
        partition_fail(Unsupported);
    std::optional<schema::LoadPressure> declared;
    const auto scan = [&](const auto& list) {
        for (std::size_t i = 0; i < list.size(); ++i) {
            math.visit(1);
            const auto entry = partition_take(list.at(partition_index(i))).record();
            if (const auto* value = std::get_if<schema::LoadPressure>(&entry)) {
                if (declared)
                    partition_fail(Unsupported);
                declared.emplace(*value);
            }
        }
    };
    scan(member.loads);
    scan(transient->loads);
    if (!declared)
        partition_fail(InvalidInput);
    const auto region = declared->region.record();
    const auto target = region.target.record();
    if (target.kind.selected() != decltype(target.kind.selected())::ItemShell ||
        target.id.unsigned_value() != bound.shell().value() ||
        region.geometry.unsigned_value() != geometry)
        partition_fail(InvalidInput);
    // A single parametric mid-surface, with its two physical outer traces.
    const auto side = region.side.selected();
    if (region.kind.selected() != decltype(region.kind.selected())::ItemFace ||
        region.boundary.unsigned_value() != 0 ||
        (side != decltype(side)::ItemLower && side != decltype(side)::ItemUpper))
        partition_fail(Unsupported);
    const auto field = declared->spatial.record();
    const auto* constant = std::get_if<schema::ReferenceFieldConstant>(&field);
    if (!constant)
        partition_fail(Unsupported);
    if (constant->value.size() != 1)
        partition_fail(InvalidInput);
    math.admit();
    constexpr io::SchemaDimension pascals{{-1, 1, -2, 0}};
    const auto value = case_pg_load_detail::read_quantity(
        source, partition_take(constant->value.at(0)), pascals, math);
    const auto factor =
        case_pg_load_detail::multiplier(source, declared->multiplier, &instant, math);
    const auto pressure = math.mul(value, factor);
    math.leaf_limits = math.limits.algebra;
    check_face_rule(bound, side == decltype(side)::ItemUpper, pressure, rule, math);
}
} // namespace

core::Result<CasePgPressureForce> evaluate_case_pg_startup_pressure(
    const io::SiCase& source, const CasePgMaterialPatch& bound,
    const case_clock_detail::Grid& clock, const PgAeroTrial& trial,
    std::span<const CasePgPressurePoint> rule, std::optional<CasePgPressureDirection> direction,
    const CasePgPressureLimits& limits, core::ResourcePlan& plan) noexcept {
    return s::detail::partition_entry([&]() -> core::Result<CasePgPressureForce> {
        s::detail::ReferenceArithmetic math{limits.reference, plan};
        math.cancel();
        check_pressure_input(source, bound, clock, trial, rule, math);
        const auto rest = remaining(math);
        const CasePgPressureLimits caps{rest, limits.derivative_error, limits.force_error_newtons,
                                        limits.maximum_rational_bits,
                                        limits.maximum_interval_steps};
        auto result = s::detail::partition_take(
            evaluate_case_pg_prescribed_pressure(bound, trial, rule, direction, caps, plan));
        account(math, result.reference_work);
        result.reference_work = math.info();
        return result;
    });
}
} // namespace uvlas::coupling::detail
