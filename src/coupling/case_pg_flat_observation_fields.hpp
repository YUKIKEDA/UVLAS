#pragma once

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_polynomials.hpp"

#include <utility>
#include <uvlas/structure/pg_shell_material.hpp>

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
inline void
require_case_pg_flat_observation_condition(const io::SiCase& si, const auto& basis,
                                           const io::schema::Comparison& comparison,
                                           structure::detail::ReferenceArithmetic& math) {
    using namespace structure::detail;
    const auto* named = std::get_if<io::schema::BasisWorldMaterial>(&basis);
    if ((named && named->kind.selected() != decltype(named->kind.selected())::ItemWorld) ||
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

// The columns of a Case rotation are the observation axes in world coordinates.
// An empty buffer is the world basis and costs no additional matrix storage.
using FlatObservationAxes = std::array<structure::ExactRational, 9>;
inline core::PlannedBuffer<FlatObservationAxes>
read_flat_observation_axes(const io::SiCase& si, const auto& basis,
                           structure::detail::ReferenceArithmetic& math) {
    using namespace structure::detail;
    const auto* frame = std::get_if<io::schema::BasisExplicit>(&basis);
    if (!frame)
        return {};
    auto storage =
        partition_take(math.plan.allocate<FlatObservationAxes>(1, core::Operation::PrepareModel));
    auto& rotation = storage.values().front();
    for (core::Index i = 0; i < 3; ++i) {
        const auto row = partition_take(frame->rotation.at(i));
        for (core::Index j = 0; j < 3; ++j)
            rotation[static_cast<std::size_t>(i * 3 + j)] =
                read_case_pg_flat_observation_scalar(si, partition_take(row.at(j)), {}, math);
    }
    const structure::PgCartesianExactPosition origin{};
    const auto one = math.constant("1");
    validate_frame(math, {rotation, origin, one});
    return storage;
}

inline void express_flat_observation(const FlatObservationAxes& axes,
                                     structure::PgShellCartesianEnclosure& vector,
                                     structure::detail::ReferenceArithmetic& math) {
    structure::PgShellCartesianEnclosure local;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            const auto& scale = axes[3 * j + i];
            if (scale.sign() == 0)
                continue;
            const auto& x = vector[j];
            local[i].lower =
                math.add(local[i].lower, math.mul(scale, scale.sign() > 0 ? x.lower : x.upper));
            local[i].upper =
                math.add(local[i].upper, math.mul(scale, scale.sign() > 0 ? x.upper : x.lower));
        }
    vector = std::move(local);
}

} // namespace uvlas::coupling::detail
