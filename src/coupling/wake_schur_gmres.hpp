#pragma once

#include "numerics/compensated.hpp"

#include <cmath>
#include <limits>
#include <uvlas/numerics/gmres_solve.hpp>

namespace uvlas::coupling::detail {

/// Explicit small-system action after eliminating circulation. Each material
/// particle owns three consecutive axes. Freeze the projected Jacobian and
/// the positive inverse time coefficients for one Newton linearization.
class WakeSchurSystem final : public numerics::linear::GmresOperator,
                              public numerics::linear::FixedPreconditioner {
public:
    /// Column-major velocity derivatives, in 1/s. One fixed h or 2h/3 in s per point.
    [[nodiscard]] static core::Result<WakeSchurSystem>
    prepare(std::span<const double> jacobian, std::span<const double> inverse_time_coefficients,
            numerics::linear::FixedPreconditionerIdentity identity,
            core::ResourcePlan& plan) noexcept {
        const auto count = inverse_time_coefficients.size();
        if (count == 0 ||
            count > static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max()) / 3)
            return fail(core::FailureCode::InvalidInput);
        const auto particles = static_cast<core::Index>(count);
        const auto n = particles * 3;
        auto matrix = numerics::DenseReal::copy({n, n, n}, jacobian, plan, operation);
        if (!matrix)
            return std::unexpected(matrix.error());
        for (const double value : inverse_time_coefficients) {
            if (!std::isfinite(value))
                return fail(core::FailureCode::Nonfinite);
            if (value <= 0.)
                return fail(core::FailureCode::InvalidInput);
        }
        auto factors = numerics::DenseReal::copy({particles, 1, particles},
                                                 inverse_time_coefficients, plan, operation);
        if (!factors)
            return std::unexpected(factors.error());
        return WakeSchurSystem(std::move(*matrix), std::move(*factors), identity);
    }

    [[nodiscard]] core::Index order() const noexcept override {
        return matrix_.shape().rows;
    }
    [[nodiscard]] numerics::linear::Context context() const noexcept override {
        return identity_.target;
    }
    [[nodiscard]] numerics::linear::FixedPreconditionerIdentity identity() const noexcept override {
        return identity_;
    }
    [[nodiscard]] core::Result<void> validate_frozen_state() const noexcept override {
        // The only writable access is inside prepare. Reject moved-from snapshots.
        if (order() == 0)
            return fail(core::FailureCode::InvalidInput);
        return {};
    }
    [[nodiscard]] core::Result<void> apply_word(std::span<const double> x, std::span<double> high,
                                                std::span<double> low,
                                                std::span<double> error) const noexcept override {
        const auto n = static_cast<std::size_t>(order());
        if (!n || x.size() != n || high.size() != n || low.size() != n || error.size() != n)
            return fail(core::FailureCode::InvalidInput);
        auto eft = numerics::detail::CheckedEft::prepare();
        if (!eft)
            return std::unexpected(eft.error());
        const auto coefficients = matrix_.values();
        for (std::size_t i = 0; i < n; ++i) {
            numerics::detail::CompensatedAccumulator sum;
            for (std::size_t j = 0; j < n; ++j) {
                const auto step = sum.product(coefficients[j * n + i], x[j], 1., *eft);
                if (!step)
                    return step;
            }
            const auto words = sum.result_words(*eft);
            if (!words)
                return std::unexpected(words.error());
            if (!std::isfinite(words->error))
                return fail(core::FailureCode::PrecisionUnresolved);
            high[i] = words->value.hi;
            low[i] = words->value.lo;
            error[i] = words->error;
        }
        return {};
    }
    [[nodiscard]] core::Result<void>
    absolute_action_lower(std::span<const double> weights,
                          std::span<double> lower) const noexcept override {
        const auto n = static_cast<std::size_t>(order());
        if (!n || weights.size() != n || lower.size() != n)
            return fail(core::FailureCode::InvalidInput);
        for (const auto w : weights) {
            if (!std::isfinite(w))
                return fail(core::FailureCode::Nonfinite);
            if (w < 0.)
                return fail(core::FailureCode::InvalidInput);
        }
        const auto coefficients = matrix_.values();
        for (std::size_t i = 0; i < n; ++i) {
            double sum = 0.;
            for (std::size_t j = 0; j < n; ++j) {
                const double product = std::abs(coefficients[j * n + i]) * weights[j];
                const double next = sum + std::nextafter(product, 0.);
                if (!std::isfinite(product) || !std::isfinite(next))
                    return fail(core::FailureCode::PrecisionUnresolved);
                sum = std::nextafter(next, 0.);
            }
            lower[i] = sum;
        }
        return {};
    }
    [[nodiscard]] core::Result<void> apply(std::span<const double> residual,
                                           std::span<double> correction) const noexcept override {
        const auto n = static_cast<std::size_t>(order());
        if (!n || residual.size() != n || correction.size() != n)
            return fail(core::FailureCode::InvalidInput);
        for (std::size_t i = 0; i < n; ++i) {
            if (!std::isfinite(residual[i]))
                return fail(core::FailureCode::Nonfinite);
            const double value = residual[i] * factors_.values()[i / 3];
            if (!std::isfinite(value) || (value == 0. && residual[i] != 0.))
                return fail(core::FailureCode::PrecisionUnresolved);
            correction[i] = value;
        }
        return {};
    }

private:
    static constexpr auto operation = core::Operation::SolveLinear;
    static auto fail(core::FailureCode code) noexcept -> std::unexpected<core::Failure> {
        return std::unexpected(core::Failure{code, operation});
    }
    WakeSchurSystem(numerics::DenseReal matrix, numerics::DenseReal factors,
                    numerics::linear::FixedPreconditionerIdentity identity) noexcept
        : matrix_(std::move(matrix)), factors_(std::move(factors)), identity_(identity) {}
    numerics::DenseReal matrix_, factors_;
    numerics::linear::FixedPreconditionerIdentity identity_;
};

} // namespace uvlas::coupling::detail
