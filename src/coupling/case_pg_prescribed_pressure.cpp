#include "case_pg_prescribed_pressure.hpp"

#include "case_pg_interval_private.hpp"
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
} // namespace uvlas::coupling::detail
