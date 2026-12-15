#pragma once
#include "case_pg_chart.hpp"
#include "io/si_case_detail.hpp"
#include "pg_aero_attachment.hpp"
#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail::case_pg_load_detail {
namespace pg = structure;
namespace s = io::schema;
using core::FailureCode;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;
using R = pg::ExactRational;

template <class Field>
R read_quantity(const io::SiCase& source, Field value, io::SchemaDimension units,
                ReferenceArithmetic& math) {
    math.charge();
    const auto recipe = partition_take(source.quantity(value)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(FailureCode::InvalidInput);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

inline R multiplier(const io::SiCase& source, decltype(s::LoadTraction::multiplier) field,
                    const R* instant, ReferenceArithmetic& math) {
    constexpr io::SchemaDimension seconds{{0, 0, 1, 0}}, dimensionless{{0, 0, 0, 0}};
    const auto time = field.record();
    if (const auto* constant = std::get_if<s::TimeSeriesConstant>(&time)) {
        if (constant->value.size() != 1)
            partition_fail(FailureCode::InvalidInput);
        return read_quantity(source, partition_take(constant->value.at(0)), dimensionless, math);
    }
    const auto* polynomial = std::get_if<s::TimeSeriesPolynomial>(&time);
    if (instant == nullptr || polynomial == nullptr)
        partition_fail(FailureCode::Unsupported);
    if (polynomial->domain.size() != 2 || polynomial->coefficients.size() == 0)
        partition_fail(FailureCode::InvalidInput);
    const auto begin =
        read_quantity(source, partition_take(polynomial->domain.at(0)), seconds, math);
    const auto end = read_quantity(source, partition_take(polynomial->domain.at(1)), seconds, math);
    const auto origin = read_quantity(source, polynomial->origin, seconds, math);
    const auto scale = read_quantity(source, polynomial->scale, seconds, math);
    if (scale.sign() <= 0 || math.compare(begin, end) >= 0 || math.compare(*instant, begin) < 0 ||
        math.compare(*instant, end) >= 0)
        partition_fail(FailureCode::InvalidInput);

    const auto x = math.div(math.sub(*instant, origin), scale);
    R multiplier;
    for (auto i = partition_index(polynomial->coefficients.size()); i > 0; --i) {
        math.visit(1);
        const auto coefficients = partition_take(polynomial->coefficients.at(i - 1));
        if (coefficients.size() != 1)
            partition_fail(FailureCode::InvalidInput);
        const auto coefficient =
            read_quantity(source, partition_take(coefficients.at(0)), dimensionless, math);
        multiplier = math.add(math.mul(multiplier, x), coefficient);
    }
    return multiplier;
}

inline const R& startup_time(const io::SiCase& source, const CasePgMaterialPatch& bound,
                             const case_clock_detail::Grid& clock, const PgAeroTrial& trial,
                             ReferenceArithmetic& math) {
    const auto state = partition_take(trial.startup_state());
    const auto view = partition_take(trial.kinematics());
    const auto address = view.address;
    const auto& typed = partition_take(source.source_case()).get();
    const auto identity = partition_take(typed.identity());
    if (!io::detail::same_identity(identity, bound.source()) ||
        !io::detail::same_identity(identity, view.source) ||
        !io::detail::same_identity(identity, clock.source) ||
        state.patch != partition_take(bound.patch().info()).identity ||
        address.stamp != clock.stamp || view.time.stamp != address.stamp ||
        address.side != aero::detail::pchip::RequestedSide::Right ||
        view.time.side != address.side || address.step != 0 ||
        address.interval >= clock.intervals.size())
        partition_fail(FailureCode::StaleGeneration);
    const auto& time = clock.intervals.values()[address.interval].begin;
    if (pg::detail::partition_bits(time) > math.limits.algebra.maximum_value_bits)
        partition_fail(FailureCode::ResourceExceeded);
    const auto exact =
        partition_take(io::detail::copy_rational_words(time, math.plan, math.limits.cancellation));
    const auto expected = exact.view();
    const auto same = [&](auto left, auto right) {
        return std::ranges::equal(left, right, [&](auto a, auto b) {
            math.visit(1);
            return a == b;
        });
    };
    if (expected.sign != view.time.time.sign ||
        !same(expected.numerator, view.time.time.numerator) ||
        !same(expected.denominator, view.time.time.denominator))
        partition_fail(FailureCode::StaleGeneration);
    return time;
}
} // namespace uvlas::coupling::detail::case_pg_load_detail
