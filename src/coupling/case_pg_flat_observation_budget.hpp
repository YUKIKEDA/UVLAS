#pragma once

#include "case_pg_flat_observation_fields.hpp"

#include <uvlas/structure/pg_shell_material.hpp>

namespace uvlas::coupling::detail::flat_observation_budget {
namespace schema = io::schema;
using R = structure::ExactRational;
using structure::detail::partition_fail;
using structure::detail::partition_take;
using structure::detail::ReferenceArithmetic;

constexpr io::SchemaDimension dimensionless{{0, 0, 0, 0}}, metres{{1, 0, 0, 0}},
    force{{1, 1, -2, 0}}, moment{{2, 1, -2, 0}};
using Group = decltype(std::declval<schema::ErrorGroupRequired>().kind.selected());

template <class Field>
R nonnegative_si(const io::SiCase& source, Field field, io::SchemaDimension units,
                 ReferenceArithmetic& math) {
    auto number = read_case_pg_flat_observation_scalar(source, field, units, math);
    if (number.sign() < 0)
        partition_fail(core::FailureCode::InvalidInput);
    return number;
}

template <class Field>
R component_budget(const io::SiCase& source, const Field& budget, core::Index axis, const R& scale,
                   io::SchemaDimension units, ReferenceArithmetic& math) {
    const auto absolute =
        nonnegative_si(source, partition_take(budget.absolute.at(axis)), units, math);
    const auto relative =
        nonnegative_si(source, partition_take(budget.relative.at(axis)), dimensionless, math);
    return math.add(absolute, math.mul(relative, scale));
}

using BudgetGroups = decltype(std::declval<schema::ObservationBudget>().groups);

inline std::optional<schema::ErrorGroupRequired>
group_budget(const BudgetGroups& groups, Group kind, ReferenceArithmetic& math) {
    auto representative = kind;
    for (core::Index i = 0; std::cmp_less(i, groups.size()); ++i) {
        math.visit(1);
        const auto group = partition_take(groups.at(i)).record();
        if (const auto* cover = std::get_if<schema::ErrorGroupCoveredBy>(&group);
            cover != nullptr && cover->kind.selected() == kind) {
            representative = cover->representative.selected();
            break;
        }
    }
    for (core::Index i = 0; std::cmp_less(i, groups.size()); ++i) {
        math.visit(1);
        const auto group = partition_take(groups.at(i)).record();
        if (const auto* required = std::get_if<schema::ErrorGroupRequired>(&group);
            required != nullptr && required->kind.selected() == representative)
            return *required;
    }
    return {};
}

/// FD-11 output order, mapped to FD-09 declaration indices. Aborts on unsupported cadence.
[[nodiscard]] core::PlannedBuffer<std::size_t> selected_indices(const schema::Case&,
                                                                ReferenceArithmetic&);

/// Internal arithmetic helper. Like component_budget, aborts the current partition on failure.
[[nodiscard]] io::ScaledTwoWord enclose(const structure::PgMaterialEnclosure&, const R& allowance,
                                        ReferenceArithmetic&);

} // namespace uvlas::coupling::detail::flat_observation_budget
