#include "compare_static_observation.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <algorithm>

namespace uvlas::app {

core::Result<StaticObservationComparison> compare_static_observation(
    const ValidatedCase& input, const coupling::detail::CasePgFlatEquilibriumAccepted& accepted,
    const coupling::detail::CasePgFlatEquilibriumIdentity& expected, core::ObservationId id,
    std::span<const std::optional<structure::ExactRational>> fixed_tolerance,
    const structure::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    using core::FailureCode;
    using coupling::detail::CasePgFlatObservationKind;
    using coupling::detail::CasePgFlatObservationReference;
    constexpr auto operation = core::Operation::CertifyError;
    const auto failure = [](FailureCode code) {
        return std::unexpected(core::Failure{code, operation});
    };
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<StaticObservationComparison> {
            try {
                structure::detail::ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (!io::detail::same_identity(input.identity, expected.source) ||
                    !io::detail::same_identity(accepted.identity().source, expected.source) ||
                    accepted.identity().chart != expected.chart ||
                    accepted.identity().context != expected.context)
                    return failure(FailureCode::StaleGeneration);

                const io::detail::ObservationFileRecord* reference = nullptr;
                const auto files = input.observations.files.values();
                if (input.observations.populated > files.size())
                    return failure(FailureCode::InvalidInput);
                for (const auto& file : files.first(input.observations.populated)) {
                    math.visit(1);
                    if (!file)
                        return failure(FailureCode::InvalidInput);
                    if (!io::detail::same_identity(file->source.parent, input.identity))
                        return failure(FailureCode::StaleGeneration);
                    const auto rows = file->records.values();
                    const auto match =
                        std::ranges::lower_bound(rows, id.value(), {}, [&](const auto& row) {
                            math.visit(1);
                            return row.id.value();
                        });
                    if (match != rows.end() && match->id == id) {
                        if (reference)
                            return failure(FailureCode::InvalidInput);
                        reference = &*match;
                    }
                }
                if (!reference || reference->time_seconds.sign() != 0)
                    return failure(FailureCode::InvalidInput);
                const bool point =
                    std::holds_alternative<io::detail::ObservationFilePoint>(reference->descriptor);
                if (!point && !std::holds_alternative<io::detail::ObservationFileReaction>(
                                  reference->descriptor))
                    return failure(FailureCode::InvalidInput);
                const std::size_t count = point ? 3 : 6;
                if (fixed_tolerance.size() != count)
                    return failure(FailureCode::InvalidInput);
                math.admit(structure::detail::reference_live_rationals + 3 * count);
                std::array<std::optional<CasePgFlatObservationReference>, 6> components;
                for (std::size_t i = 0; i < count; ++i) {
                    math.visit(1);
                    const auto& component = reference->components[i];
                    if (component.has_value() != fixed_tolerance[i].has_value())
                        return failure(FailureCode::InvalidInput);
                    if (component)
                        components[i].emplace(CasePgFlatObservationReference{
                            math.copy(component->value), math.copy(component->uncertainty),
                            math.copy(*fixed_tolerance[i])});
                }
                auto remaining = limits;
                remaining.maximum_partition_visits -= math.partition_visits;
                remaining.maximum_scalar_operations -= math.scalar_operations;
                math.reserve_nested_rationals(remaining.algebra, 3 * count);
                return accepted.compare_observation(expected, id,
                                                    point ? CasePgFlatObservationKind::Displacement
                                                          : CasePgFlatObservationKind::Reaction,
                                                    std::span{components}.first(count), remaining,
                                                    plan);
            } catch (const structure::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace uvlas::app
