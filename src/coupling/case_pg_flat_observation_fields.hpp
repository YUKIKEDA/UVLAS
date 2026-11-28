#pragma once

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <utility>

namespace uvlas::coupling::detail {

template <class Record, class Observations>
Record find_case_pg_flat_observation(Observations observations, core::ObservationId id,
                                     structure::detail::ReferenceArithmetic& math) {
    using namespace structure::detail;
    for (core::Index i = 0; std::cmp_less(i, observations.size()); ++i) {
        math.visit(1);
        const auto item = partition_take(observations.at(i)).record();
        if (!std::visit([&](const auto& x) { return x.id.unsigned_value() == id.value(); }, item))
            continue;
        if (const auto* selected = std::get_if<Record>(&item))
            return *selected;
        partition_fail(core::FailureCode::Unsupported);
    }
    partition_fail(core::FailureCode::InvalidInput);
}

template <class Field>
structure::ExactRational
read_case_pg_flat_observation_scalar(const io::SiCase& si, Field field,
                                     io::SchemaDimension dimensions,
                                     structure::detail::ReferenceArithmetic& math) {
    using namespace structure::detail;
    math.charge();
    const auto recipe = partition_take(si.quantity(field)).recipe;
    if (recipe.dimensions.exponents != dimensions.exponents || recipe.pi_power != 0)
        partition_fail(core::FailureCode::InvalidInput);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

/// The same fixed-time FD-09 condition is used for physical samples and stopping tolerances.
inline void require_case_pg_flat_observation_condition(
    const io::SiCase& si, const io::schema::BasisWorldMaterial* basis,
    const io::schema::Comparison& comparison, structure::detail::ReferenceArithmetic& math) {
    using namespace structure::detail;
    if (basis == nullptr || basis->kind.selected() != decltype(basis->kind.selected())::ItemWorld ||
        comparison.statistic.selected() !=
            decltype(comparison.statistic.selected())::ItemInstantaneous ||
        comparison.side.selected() != decltype(comparison.side.selected())::ItemRight)
        partition_fail(core::FailureCode::Unsupported);
    constexpr io::SchemaDimension seconds{{0, 0, 1, 0}};
    for (core::Index i = 0; i < 2; ++i) {
        const auto time = read_case_pg_flat_observation_scalar(
            si, partition_take(comparison.window.at(i)), seconds, math);
        if (time.sign() < 0)
            partition_fail(core::FailureCode::InvalidInput);
        if (time.sign() > 0)
            partition_fail(core::FailureCode::Unsupported);
    }
}

} // namespace uvlas::coupling::detail
