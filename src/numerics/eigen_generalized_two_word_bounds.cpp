#include "backend_memory_detail.hpp"
#include "eigen_generalized_two_word.hpp"
#include "eigen_metric_bounds.hpp"
#include "sparse_spd.hpp"

namespace uvlas::numerics::eigen::detail {
namespace {
using numerics::detail::CheckedEft;
using numerics::detail::CompensatedAccumulator;
using numerics::detail::TwoWordSumEvaluation;

core::Failure failure(core::FailureCode code) noexcept {
    return {code, metric_operation};
}

double add_upper(double a, double b) noexcept {
    return add_magnitudes({0, a}, {0, b}).upper;
}

double mul_upper(double a, double b) noexcept {
    return multiply_magnitudes({0, a}, {0, b}).upper;
}

double word_upper(TwoWordValue words) noexcept {
    return add_upper(std::abs(words.hi), std::abs(words.lo));
}

TwoWordValue entry(const TwoWord<double>& matrix, std::size_t row, std::size_t col) noexcept {
    const auto offset = col * static_cast<std::size_t>(matrix.hi.shape().leading_dimension) + row;
    return {matrix.hi.values()[offset], matrix.lo.values()[offset]};
}

core::Result<void> accumulate(CompensatedAccumulator& sum, TwoWordValue a, TwoWordValue b,
                              double sign, const CheckedEft& eft) noexcept {
    for (const double x : {a.hi, a.lo}) {
        for (const double y : {b.hi, b.lo}) {
            if (x == 0 || y == 0)
                continue;
            const auto result = sum.product(x, y, sign, eft);
            if (!result)
                return arithmetic_failure(result.error());
        }
    }
    return {};
}

core::Result<TwoWordSumEvaluation> action(const TwoWord<double>& matrix, std::size_t row,
                                          const TwoWord<double>& basis, std::size_t col,
                                          std::size_t size, const CheckedEft& eft) noexcept {
    CompensatedAccumulator sum;
    for (std::size_t i = 0; i < size; ++i) {
        const auto terms = accumulate(sum, entry(matrix, row, i), entry(basis, i, col), 1, eft);
        if (!terms)
            return std::unexpected(terms.error());
    }
    auto result = sum.result_words(eft);
    if (!result)
        return arithmetic_failure(result.error());
    return *result;
}

bool valid_scale(double value) noexcept {
    return std::isfinite(value) && value > 0;
}
} // namespace

core::Result<double> qualify_two_word_original_mass(TwoWordMatrixEnclosure mass,
                                                    linear::BackendMemoryLimit memory,
                                                    core::ResourcePlan& plan) noexcept {
    using core::FailureCode;
    const auto* m = std::get_if<TwoWord<double>>(&mass.center.storage());
    if (!m)
        return std::unexpected(failure(FailureCode::PrecisionUnsupported));
    const auto order = mass.center.shape().rows;
    if (mass.center.shape().columns != order ||
        !std::cmp_equal(order, mass.absolute_error_row_sums.size()))
        return std::unexpected(failure(FailureCode::InvalidInput));
    if (order == 0)
        return 0.;
    const auto count = core::checked_extent_product(std::array{order, order}, metric_operation);
    if (!count)
        return std::unexpected(count.error());
    const auto forecast =
        core::checked_extent_product(std::array{order, order, core::Index{64}}, metric_operation);
    if (!forecast)
        return std::unexpected(forecast.error());
    const auto bytes = core::checked_byte_count(*forecast, sizeof(double), metric_operation);
    if (!bytes)
        return std::unexpected(bytes.error());
    const auto admission = linear::admit_backend_memory(
        linear::detail::BackendPlanFactory::make(*bytes, std::nullopt), memory);
    if (!admission)
        return std::unexpected(arithmetic_failure(admission.error()));
    auto offsets = plan.allocate<core::Index>(order + 1, metric_operation);
    if (!offsets)
        return std::unexpected(offsets.error());
    auto rows = plan.allocate<core::Index>(*count, metric_operation);
    if (!rows)
        return std::unexpected(rows.error());
    auto coefficients = plan.allocate<double>(*count, metric_operation);
    if (!coefficients)
        return std::unexpected(coefficients.error());
    const auto n = static_cast<std::size_t>(order);
    double shift = 0;
    for (std::size_t row = 0; row < n; ++row) {
        auto sum = mass.absolute_error_row_sums[row];
        if (!std::isfinite(sum) || sum < 0)
            return std::unexpected(failure(FailureCode::InvalidInput));
        for (std::size_t col = 0; col < n; ++col) {
            const auto a = entry(*m, row, col), b = entry(*m, col, row);
            if (a.hi != b.hi || a.lo != b.lo)
                return std::unexpected(failure(FailureCode::InvalidInput));
            sum = add_upper(sum, std::abs(a.lo));
            const auto slot = col * n + row;
            rows->values()[slot] = static_cast<core::Index>(row);
            coefficients->values()[slot] = a.hi;
        }
        shift = std::max(shift, sum);
    }
    if (!std::isfinite(shift))
        return std::unexpected(failure(FailureCode::RankUnresolved));
    for (std::size_t row = 0; row < n; ++row) {
        offsets->values()[row] = static_cast<core::Index>(row * n);
        if (shift > 0) {
            auto& diagonal = coefficients->values()[row * n + row];
            diagonal = std::nextafter(diagonal - shift, -std::numeric_limits<double>::infinity());
            if (!std::isfinite(diagonal) || diagonal <= 0)
                return std::unexpected(failure(FailureCode::RankUnresolved));
        }
    }
    offsets->values()[n] = *count;
    const auto csc = SparseReal::copy_csc(order, order, offsets->values(), rows->values(),
                                          coefficients->values(), plan, metric_operation);
    if (!csc)
        return std::unexpected(csc.error());
    const auto proof = linear::detail::qualify_sparse_positive_definite(*csc, plan);
    if (!proof) {
        if (proof.error().code == FailureCode::PrecisionUnresolved)
            return std::unexpected(failure(FailureCode::RankUnresolved));
        return arithmetic_failure(proof.error());
    }
    if (!proof->certified || !proof->shift)
        return std::unexpected(failure(FailureCode::RankUnresolved));
    return *proof->shift;
}

core::Result<TwoWordGeneralizedBounds>
bound_two_word_generalized(TwoWordMatrixEnclosure stiffness, TwoWordMatrixEnclosure mass,
                           const TwoWordGeneralizedCandidate& candidate,
                           std::span<const double> component_scales, double eigenvalue_scale,
                           double mass_scale, std::stop_token cancellation,
                           core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        metric_operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<TwoWordGeneralizedBounds> {
            using core::FailureCode;
            const auto* k = std::get_if<TwoWord<double>>(&stiffness.center.storage());
            const auto* m = std::get_if<TwoWord<double>>(&mass.center.storage());
            const auto* phi = std::get_if<TwoWord<double>>(&candidate.basis.storage());
            const auto* lambda = std::get_if<TwoWord<double>>(&candidate.eigenvalues.storage());
            if (!k || !m || !phi || !lambda)
                return std::unexpected(failure(FailureCode::PrecisionUnsupported));
            const auto order = candidate.basis.shape().rows;
            const auto square = [order](const PrecisionBuffer<double>& buffer) {
                return buffer.shape().rows == order && buffer.shape().columns == order;
            };
            const auto valid_errors = [order](std::span<const double> errors) {
                return std::cmp_equal(order, errors.size()) &&
                       std::ranges::all_of(
                           errors, [](double value) { return std::isfinite(value) && value >= 0; });
            };
            if (!square(candidate.basis) || !square(stiffness.center) || !square(mass.center) ||
                candidate.eigenvalues.shape().rows != order ||
                candidate.eigenvalues.shape().columns != 1 ||
                !valid_errors(stiffness.absolute_error_row_sums) ||
                !valid_errors(mass.absolute_error_row_sums) ||
                !std::cmp_equal(order, component_scales.size()) ||
                !std::ranges::all_of(component_scales, valid_scale) ||
                !valid_scale(eigenvalue_scale) || !valid_scale(mass_scale))
                return std::unexpected(failure(FailureCode::InvalidInput));
            if (cancellation.stop_requested())
                return std::unexpected(failure(FailureCode::Cancelled));
            if (order == 0)
                return TwoWordGeneralizedBounds{};
            const auto eft = CheckedEft::prepare();
            if (!eft)
                return arithmetic_failure(eft.error());
            const auto n = static_cast<std::size_t>(order);
            auto mass_action = plan.allocate<TwoWordSumEvaluation>(order, metric_operation);
            if (!mass_action)
                return std::unexpected(mass_action.error());
            auto gram_rows = plan.allocate<double>(order, metric_operation);
            if (!gram_rows)
                return std::unexpected(gram_rows.error());

            TwoWordGeneralizedBounds result{};
            for (std::size_t col = 0; col < n; ++col) {
                if (cancellation.stop_requested())
                    return std::unexpected(failure(FailureCode::Cancelled));
                double physical_norm_upper = 0, scaled_norm_lower = 0;
                for (std::size_t row = 0; row < n; ++row) {
                    const auto value = entry(*phi, row, col);
                    const auto bound = magnitude(value.hi, value.lo);
                    if (!bound)
                        return std::unexpected(bound.error());
                    physical_norm_upper = std::max(physical_norm_upper, bound->upper);
                    scaled_norm_lower =
                        std::max(scaled_norm_lower, scale(*bound, 1, component_scales[row]).lower);
                }
                if (scaled_norm_lower <= 0 || !std::isfinite(physical_norm_upper))
                    return std::unexpected(failure(FailureCode::PrecisionUnresolved));
                const auto eigenvalue = entry(*lambda, col, 0);
                const double lambda_upper = word_upper(eigenvalue);
                for (std::size_t row = 0; row < n; ++row) {
                    auto mf = action(*m, row, *phi, col, n, *eft);
                    if (!mf)
                        return std::unexpected(mf.error());
                    auto kf = action(*k, row, *phi, col, n, *eft);
                    if (!kf)
                        return std::unexpected(kf.error());
                    mf->error = add_upper(mf->error, mul_upper(mass.absolute_error_row_sums[row],
                                                               physical_norm_upper));
                    kf->error =
                        add_upper(kf->error, mul_upper(stiffness.absolute_error_row_sums[row],
                                                       physical_norm_upper));
                    mass_action->values()[row] = *mf;
                    CompensatedAccumulator residual;
                    if (auto status = accumulate(residual, kf->value, {1, 0}, 1, *eft); !status)
                        return std::unexpected(status.error());
                    if (auto status = accumulate(residual, mf->value, eigenvalue, -1, *eft);
                        !status)
                        return std::unexpected(status.error());
                    const auto value = residual.result_words(*eft);
                    if (!value)
                        return arithmetic_failure(value.error());
                    const auto uncertainty = add_upper(
                        value->error, add_upper(kf->error, mul_upper(lambda_upper, mf->error)));
                    const auto physical = add_upper(word_upper(value->value), uncertainty);
                    const auto r =
                        scale({0, physical}, component_scales[row], mass_scale, eigenvalue_scale);
                    result.residual =
                        std::max(result.residual, divide_bound(r.upper, scaled_norm_lower, true));
                }
                // Reuse M*phi_col for every other column. The row sums include
                // the diagonal defect, as required for ||Phi^T M Phi/m0 - I||_inf.
                for (std::size_t other = 0; other < n; ++other) {
                    CompensatedAccumulator gram;
                    double uncertainty = 0;
                    if (col == other) {
                        const auto status = gram.add(-mass_scale, *eft);
                        if (!status)
                            return arithmetic_failure(status.error());
                    }
                    for (std::size_t row = 0; row < n; ++row) {
                        const auto left = entry(*phi, row, other);
                        const auto& mf = mass_action->values()[row];
                        const auto status = accumulate(gram, left, mf.value, 1, *eft);
                        if (!status)
                            return std::unexpected(status.error());
                        uncertainty = add_upper(uncertainty, mul_upper(word_upper(left), mf.error));
                    }
                    const auto value = gram.result_words(*eft);
                    if (!value)
                        return arithmetic_failure(value.error());
                    const auto defect = divide_bound(
                        add_upper(word_upper(value->value), add_upper(value->error, uncertainty)),
                        mass_scale, true);
                    if (col == other)
                        result.normalization = std::max(result.normalization, defect);
                    auto& row_sum = gram_rows->values()[other];
                    row_sum = add_upper(row_sum, defect);
                    result.orthogonality = std::max(result.orthogonality, row_sum);
                }
            }
            if (cancellation.stop_requested())
                return std::unexpected(failure(FailureCode::Cancelled));
            if (!std::isfinite(result.residual) || !std::isfinite(result.normalization) ||
                !std::isfinite(result.orthogonality))
                return std::unexpected(failure(FailureCode::PrecisionUnresolved));
            return result;
        });
}

} // namespace uvlas::numerics::eigen::detail
