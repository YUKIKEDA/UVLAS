#pragma once

#include "aero/local_geometry_bounds_private.hpp"
#include "aero/p1_interval_private.hpp"
#include "aero/p1_shared_kernel.hpp"

#include <cmath>
#include <uvlas/numerics/linear_solve.hpp>

namespace uvlas::coupling::detail::enclosed_linear {
namespace a = aero::detail;
namespace p = a::p1;
namespace linear = numerics::linear;

[[noreturn]] inline void reject(core::FailureCode code) {
    throw p::ArithmeticFailure{code};
}

inline p::Interval finite_word(double value) {
    if (!std::isfinite(value))
        reject(core::FailureCode::Nonfinite);
    return a::decode_p1_word(value);
}

inline p::Interval word_enclosure(const a::ScalarWords& words, p::Work& work) {
    work.step();
    if (const auto* single = std::get_if<a::SingleWord>(&words))
        return finite_word(single->value);
    const auto& pair = std::get<a::DoubleWord>(words);
    return p::add(finite_word(pair.high), finite_word(pair.low), work);
}

inline p::Interval physical_enclosure(const a::ScaledEnclosure& value, p::Work& work) {
    const auto center = word_enclosure(value.center(), work);
    const auto error = finite_word(value.radius());
    return p::scale({p::subtract(center, error, work).lower, p::add(center, error, work).upper},
                    value.exponent());
}

inline double project_binary64(const p::Interval& source, const p::Interval& budget,
                               a::LocalRootScratch& scratch, p::Work& work) {
    work.step();
    const auto scaled = a::enclose_p1_value(source, core::Precision::Binary64, scratch);
    const auto center = scaled.center();
    const auto* word = std::get_if<a::SingleWord>(&center);
    if (word == nullptr)
        reject(core::FailureCode::PrecisionUnsupported);
    const auto value = std::scalbn(word->value, scaled.exponent());
    if (!std::isfinite(value))
        reject(core::FailureCode::PrecisionUnresolved);
    const auto error = p::absolute(p::subtract(source, finite_word(value), work));
    if (p::compare(error.upper, budget.lower) > 0)
        reject(core::FailureCode::PrecisionUnresolved);
    return value;
}

inline double project_binary64(const p::Interval& source, double budget,
                               a::LocalRootScratch& scratch, p::Work& work) {
    return project_binary64(source, finite_word(budget), scratch, work);
}

/// p1's upper endpoint is an exact positive dyadic. Round upward explicitly,
/// preserving any nonzero subnormal ratio whose lower binary64 word is zero.
inline double outward_word(const p::Bound& upper) {
    if (upper.mantissa == 0)
        return 0.;
    const auto bits = static_cast<std::int64_t>(p::bits(upper.mantissa));
    const auto shift =
        std::max({std::int64_t{0}, bits - 53, -1074 - static_cast<std::int64_t>(upper.power)});
    if (shift >= bits)
        return std::numeric_limits<double>::denorm_min();
    const auto shifted = static_cast<unsigned>(shift);
    const p::Integer floor = upper.mantissa >> shifted;
    const auto word = std::scalbn(floor.convert_to<double>(),
                                  p::exponent(static_cast<std::int64_t>(upper.power) + shift));
    return (floor << shifted) == upper.mantissa
               ? word
               : std::nextafter(word, std::numeric_limits<double>::infinity());
}

inline a::DoubleWord project_two_word(const p::Interval& source, const p::Interval& budget,
                                      a::LocalRootScratch& scratch, p::Work& work) {
    const auto enclosure = a::enclose_p1_value(source, core::Precision::TwoWord, scratch);
    const auto words = std::get<a::DoubleWord>(enclosure.center());
    const a::DoubleWord projected{std::scalbn(words.high, enclosure.exponent()),
                                  std::scalbn(words.low, enclosure.exponent())};
    if (!std::isfinite(projected.high) || !std::isfinite(projected.low))
        reject(core::FailureCode::PrecisionUnresolved);
    const auto error = p::absolute(p::subtract(source, word_enclosure(projected, work), work));
    if (p::compare(error.upper, budget.lower) > 0)
        reject(core::FailureCode::PrecisionUnresolved);
    return projected;
}

class ResidualCheck {
public:
    ResidualCheck(linear::Norm norm, double absolute, double relative) noexcept
        : norm_(norm), absolute_(absolute), relative_(relative) {}

    void add(const p::Interval& original, const p::Interval& rhs, double scale, p::Work& work) {
        const auto tolerance =
            p::add(p::multiply(finite_word(absolute_), finite_word(scale), work),
                   p::multiply(finite_word(relative_), p::absolute(rhs), work), work);
        const auto magnitude = p::absolute(original);
        if (p::compare(magnitude.upper, {}) == 0)
            return;
        if (p::compare(magnitude.lower, tolerance.upper) > 0)
            reject(core::FailureCode::LinearUnconverged);
        if (p::compare(tolerance.lower, {}) <= 0)
            reject(core::FailureCode::PrecisionUnresolved);
        const auto ratio = p::divide(magnitude, tolerance, work);
        if (norm_ == linear::Norm::L2)
            sum_squared_ = p::add(sum_squared_, p::multiply(ratio, ratio, work), work);
        else {
            check_at_most_one(ratio);
            if (p::compare(ratio.upper, maximum_) > 0)
                maximum_ = ratio.upper;
        }
    }

    [[nodiscard]] double normalized_upper(p::Work& work) const {
        return outward_word(
            norm_ == linear::Norm::L2 ? p::root_bound(sum_squared_.upper, true, work) : maximum_);
    }

    void finish() const {
        if (norm_ == linear::Norm::L2)
            check_at_most_one(sum_squared_);
    }

private:
    static void check_at_most_one(const p::Interval& value) {
        const auto one = p::integer(1).lower;
        if (p::compare(value.lower, one) > 0)
            reject(core::FailureCode::LinearUnconverged);
        if (p::compare(value.upper, one) > 0)
            reject(core::FailureCode::PrecisionUnresolved);
    }
    linear::Norm norm_;
    double absolute_, relative_;
    p::Interval sum_squared_{};
    p::Bound maximum_{};
};

} // namespace uvlas::coupling::detail::enclosed_linear
