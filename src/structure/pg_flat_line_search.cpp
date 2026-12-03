#include "pg_flat_line_search.hpp"

#include "pg_reference_arithmetic.hpp"

namespace uvlas::structure::detail {
namespace {
constexpr auto operation = core::Operation::AdvanceTrial;
constexpr std::uint64_t n4_maximum_line_search_candidates = 12; // N4-05

core::Failure line_failure(const PartitionAbort& error) noexcept {
    return {error.failure.code, operation, error.failure.details};
}

void require_ordered(const PgMaterialEnclosure& value, ReferenceArithmetic& arithmetic) {
    if (arithmetic.compare(value.lower, value.upper) > 0)
        partition_fail(core::FailureCode::InvalidInput);
}

PgMaterialEnclosure evaluate(const std::array<PgMaterialEnclosure, 5>& coefficients,
                             const ExactRational& positive_step, ReferenceArithmetic& arithmetic) {
    auto lower = arithmetic.copy(coefficients.back().lower);
    auto upper = arithmetic.copy(coefficients.back().upper);
    for (auto power = coefficients.size() - 1; power > 0; --power) {
        lower = arithmetic.add(coefficients[power - 1].lower, arithmetic.mul(lower, positive_step));
        upper = arithmetic.add(coefficients[power - 1].upper, arithmetic.mul(upper, positive_step));
    }
    return {std::move(lower), std::move(upper)};
}
} // namespace

core::Result<PgFlatLineSearch>
PgFlatLineSearch::prepare(const std::array<PgMaterialEnclosure, 5>& coefficients,
                          const PgMaterialEnclosure& force_direction_dual,
                          const ExactRational& minimum_step, std::uint64_t maximum_candidates,
                          const PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatLineSearch> {
            try {
                ReferenceArithmetic arithmetic{limits, plan};
                arithmetic.admit();
                if (maximum_candidates == 0 || minimum_step.sign() <= 0 ||
                    arithmetic.compare(minimum_step, arithmetic.constant("1")) > 0) {
                    partition_fail(core::FailureCode::InvalidInput);
                }
                require_ordered(force_direction_dual, arithmetic);
                if (force_direction_dual.upper.sign() >= 0)
                    partition_fail(core::FailureCode::PrecisionUnresolved);
                std::array<PgMaterialEnclosure, 5> owned;
                for (std::size_t i = 0; i < owned.size(); ++i) {
                    const auto& coefficient = coefficients[i];
                    require_ordered(coefficient, arithmetic);
                    owned[i] = {arithmetic.copy(coefficient.lower),
                                arithmetic.copy(coefficient.upper)};
                }
                // The linear coefficient and g·Δr enclose the same derivative.
                if (arithmetic.compare(owned[1].lower, force_direction_dual.upper) > 0 ||
                    arithmetic.compare(owned[1].upper, force_direction_dual.lower) < 0) {
                    partition_fail(core::FailureCode::PrecisionUnresolved);
                }
                auto slope = arithmetic.copy(force_direction_dual.lower);
                auto minimum = arithmetic.copy(minimum_step);
                arithmetic.cancel();
                return PgFlatLineSearch{
                    std::move(owned), std::move(slope), std::move(minimum),
                    std::min(maximum_candidates, n4_maximum_line_search_candidates),
                    arithmetic.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(line_failure(error));
            }
        });
}

core::Result<PgFlatLineCandidate> PgFlatLineSearch::next(const PgReferenceLimits& limits,
                                                         core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatLineCandidate> {
            try {
                ReferenceArithmetic arithmetic{limits, plan};
                arithmetic.cancel();
                if (minimum_.sign() == 0)
                    partition_fail(core::FailureCode::StaleGeneration);
                if (consumed_ == maximum_)
                    partition_fail(core::FailureCode::NonlinearUnconverged);
                arithmetic.admit();
                auto step = consumed_ == 0 ? arithmetic.constant("1")
                                           : arithmetic.div(previous_, arithmetic.constant("2"));
                if (arithmetic.compare(step, minimum_) < 0)
                    partition_fail(core::FailureCode::NonlinearUnconverged);
                auto trial = evaluate(coefficients_, step, arithmetic);
                const auto decrease = arithmetic.div(arithmetic.mul(step, slope_floor_),
                                                     arithmetic.constant("10000"));
                const auto target = arithmetic.add(coefficients_.front().lower, decrease);
                const auto sufficient = arithmetic.compare(trial.upper, target) <= 0;
                auto retained_step = arithmetic.copy(step);
                arithmetic.cancel();
                previous_ = std::move(retained_step);
                ++consumed_;
                return PgFlatLineCandidate{std::move(step), std::move(trial), sufficient,
                                           arithmetic.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(line_failure(error));
            }
        });
}

} // namespace uvlas::structure::detail
