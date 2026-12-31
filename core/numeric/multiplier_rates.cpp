#include "numeric/multiplier_rates.hpp"

#include <algorithm>
#include <cmath>
#include <new>
#include <stdexcept>

namespace uvlas::numeric {
namespace {
using Q = boost::multiprecision::cpp_rational;
using Z = boost::multiprecision::cpp_int;
using I = RateInterval;
Q exact(WordPair x) {
    if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
        throw Code::Nonfinite;
    return Q(x.hi) + Q(x.lo);
}
I add(const I& a, const I& b) {
    return {a.lower + b.lower, a.upper + b.upper};
}
I scale(const I& a, const Q& c) {
    if (c < 0)
        return {a.upper * c, a.lower * c};
    return {a.lower * c, a.upper * c};
}
enum class Series { Circular, Hyperbolic };
// atan or atanh on [0,1/2]. Keep the leading x outside the sum so that
// even a subnormal low word divided by a maximal high word keeps its sign.
// Powers and terms use directed integer rounding on a common binary grid.
I series(const Q& x, Series kind, const std::stop_token& stop) {
    if (x < 0 || 2 * x > 1)
        throw Code::PrecisionUnresolved;
    if (x == 0)
        return {};
    constexpr unsigned count = 112;
    const Z unit = Z(1) << (2 * count);
    const Q square = x * x;
    const Z n = numerator(square) * unit, d = denominator(square);
    const Z floor = n / d, ceil = (n + d - 1) / d;
    Z low = unit, high = unit, a = 0, b = 0;
    for (unsigned j = 0; j < count; ++j) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        const unsigned odd = 2 * j + 1;
        const Z l = low / odd, u = (high + odd - 1) / odd;
        if (kind == Series::Circular && j % 2 != 0) {
            a -= u;
            b -= l;
        } else {
            a += l;
            b += u;
        }
        low = (low * floor) >> (2 * count);
        high = (high * ceil + unit - 1) >> (2 * count);
    }
    // Absolute omitted tail <= 4^(-count) * 4/(3*(2*count+1)).
    return {x * Q(a - 1, unit), x * Q(b + 1, unit)};
}
I half_log(Q square, const std::stop_token& stop) {
    // Invert first to avoid cancellation of two log(2) terms just below 1.
    const bool invert = square < 1;
    if (invert)
        square = 1 / square;
    auto exponent = boost::multiprecision::msb(numerator(square)) -
                    boost::multiprecision::msb(denominator(square));
    if (square < (Z(1) << exponent))
        --exponent;
    const Q r = square / (Z(1) << exponent);
    auto result = series((r - 1) / (r + 1), Series::Hyperbolic, stop);
    if (exponent)
        result = add(result, scale(series(Q(1, 3), Series::Hyperbolic, stop), exponent));
    return invert ? scale(result, -1) : result;
}
I argument(const Q& x, const Q& y, const std::stop_token& stop) {
    if (x > 0 && y == 0)
        return {};
    auto atan_small = [&](const Q& t) { return series(t, Series::Circular, stop); };
    // Machin's identity. The negative real axis uses +pi even for -0.
    const auto pi = add(scale(atan_small(Q(1, 5)), 16), scale(atan_small(Q(1, 239)), -4));
    const Q a = abs(x), b = abs(y);
    const Q r = std::min(a, b) / std::max(a, b);
    auto angle = 2 * r <= 1 ? atan_small(r)
                            : add(scale(pi, Q(1, 4)), scale(atan_small((1 - r) / (1 + r)), -1));
    if (b > a)
        angle = add(scale(pi, Q(1, 2)), scale(angle, -1));
    if (x < 0)
        angle = add(pi, scale(angle, -1));
    return y < 0 ? scale(angle, -1) : angle;
}
} // namespace
Result<MultiplierRates> multiplier_rates(Multiplier z, const Q& step,
                                         const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (step <= 0)
        throw Code::InvalidInput;
    const Q x = exact(z.real), y = exact(z.imag);
    if (x == 0 && y == 0)
        return MultiplierRates{RootKind::Zero, false, std::nullopt};
    const auto kind = y != 0  ? RootKind::Oscillatory
                      : x > 0 ? RootKind::PositiveReal
                              : RootKind::NegativeReal;
    const Q inverse = 1 / step;
    return MultiplierRates{kind, x == 1 && y == 0,
                           PrincipalRates{scale(half_log(x * x + y * y, stop), inverse),
                                          scale(argument(x, y, stop), inverse)}};
} catch (Code code) {
    return std::unexpected(Failure(code, "j1.multiplier_rates"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.multiplier_rates"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.multiplier_rates"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.multiplier_rates"));
}
namespace {
template <bool half>
Result<RateInterval> growth_change(Multiplier coarse, Multiplier fine, const Q& step,
                                   const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (step <= 0)
        throw Code::InvalidInput;
    const Q a = exact(coarse.real), b = exact(coarse.imag);
    const Q x = exact(fine.real), y = exact(fine.imag);
    const Q c = a * a + b * b, f = x * x + y * y;
    if (c == 0 || f == 0)
        throw Code::EigenCoverageUnresolved;
    // Take the ratio exactly before the logarithm. Individual logs may
    // have overlapping enclosures even when the difference is nonzero.
    const Q ratio = half ? Q(f * f / c) : Q(f / c);
    return scale(half_log(ratio, stop), 1 / step);
} catch (Code code) {
    return std::unexpected(Failure(code, half ? "j1.half_step_growth" : "j1.same_step_growth"));
} catch (const std::bad_alloc&) {
    return std::unexpected(
        Failure(Code::ResourceExceeded, half ? "j1.half_step_growth" : "j1.same_step_growth"));
} catch (const std::length_error&) {
    return std::unexpected(
        Failure(Code::ResourceExceeded, half ? "j1.half_step_growth" : "j1.same_step_growth"));
} catch (...) {
    return std::unexpected(
        Failure(Code::PrecisionUnresolved, half ? "j1.half_step_growth" : "j1.same_step_growth"));
}
template <bool half>
Result<StepPhase> phase_change(Multiplier coarse, Multiplier fine, const Q& step,
                               const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (step <= 0)
        throw Code::InvalidInput;
    const Q a = exact(coarse.real), b = exact(coarse.imag);
    const Q x = exact(fine.real), y = exact(fine.imag);
    // Arg(fine^k * conj(coarse)), k=2 or 1, is the wrapped difference. Form the
    // product exactly: subtracting rounded arguments can lose the sign
    // across the cut, including when the low word alone breaks the tie.
    const Q u = half ? Q(x * x - y * y) : x, v = half ? Q(2 * x * y) : y;
    const Q real = u * a + v * b, imag = v * a - u * b;
    if (imag == 0 && real <= 0)
        throw Code::EigenCoverageUnresolved;
    const I delta = argument(real, imag, stop);
    const I c = argument(a, b, stop), f = scale(argument(x, y, stop), half ? 2 : 1);
    const I winding = add(add(f, scale(c, -1)), scale(delta, -1));
    const I pi = argument(-1, 0, stop);
    // The winding is exactly one of -2pi, 0 and 2pi.
    int turns = 0;
    if (winding.lower > pi.upper)
        turns = 1;
    else if (winding.upper < -pi.upper)
        turns = -1;
    else if (winding.lower <= -pi.lower || winding.upper >= pi.lower)
        throw Code::PrecisionUnresolved;
    auto hz = [&](const I& angle) -> I {
        const Q low = angle.lower > 0 ? angle.lower : angle.upper < 0 ? Q(-angle.upper) : Q(0);
        const Q high = std::max(abs(angle.lower), abs(angle.upper));
        return {low / (2 * pi.upper * step), high / (2 * pi.lower * step)};
    };
    return StepPhase{turns, scale(delta, 1 / step), hz(add(c, scale(pi, 2 * turns))), hz(f)};
} catch (Code code) {
    return std::unexpected(Failure(code, half ? "j1.half_step" : "j1.same_step"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, half ? "j1.half_step" : "j1.same_step"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, half ? "j1.half_step" : "j1.same_step"));
} catch (...) {
    return std::unexpected(
        Failure(Code::PrecisionUnresolved, half ? "j1.half_step" : "j1.same_step"));
}
} // namespace
Result<RateInterval> half_step_growth(Multiplier a, Multiplier b, const Q& h,
                                      const std::stop_token& stop) noexcept {
    return growth_change<true>(a, b, h, stop);
}
Result<StepPhase> compare_half_step(Multiplier a, Multiplier b, const Q& h,
                                    const std::stop_token& stop) noexcept {
    return phase_change<true>(a, b, h, stop);
}
Result<RateInterval> same_step_growth(Multiplier a, Multiplier b, const Q& h,
                                      const std::stop_token& stop) noexcept {
    return growth_change<false>(a, b, h, stop);
}
Result<StepPhase> compare_same_step(Multiplier a, Multiplier b, const Q& h,
                                    const std::stop_token& stop) noexcept {
    return phase_change<false>(a, b, h, stop);
}
static Result<PhaseLoop> phase_loop(StepMultipliers parent, StepMultipliers child, bool half,
                                    const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    struct Point {
        Q x, y;
    };
    const auto read = [](Multiplier z) { return Point{exact(z.real), exact(z.imag)}; };
    const auto a = read(parent.coarse), b = read(parent.fine);
    const auto c = read(child.coarse), d = read(child.fine);
    // Shift the second principal argument to be nearest to the first.
    // Only a crossing of the negative real axis can require a turn.
    const auto lift = [](const Point& from, const Point& to) {
        const Q cross = from.x * to.y - from.y * to.x;
        if (cross == 0 && from.x * to.x + from.y * to.y <= 0)
            throw Code::EigenCoverageUnresolved;
        if (from.y >= 0 && to.y < 0 && cross > 0)
            return 1;
        if (from.y < 0 && to.y >= 0 && cross < 0)
            return -1;
        return 0;
    };
    const auto refine = [&](const Point& coarse, const Point& fine) {
        if (!half)
            return lift(fine, coarse);
        // Twice the fine angle lies in (-2pi,2pi]. At -pi the
        // principal representative is +pi and must be shifted down.
        const int turns = fine.y < 0 ? (fine.x <= 0 ? -1 : 0) : (fine.x < 0 ? 1 : 0);
        return turns + lift({fine.x * fine.x - fine.y * fine.y, 2 * fine.x * fine.y}, coarse);
    };
    const int kc = lift(a, c), kf = lift(b, d), p = refine(a, b), q = refine(c, d);
    return PhaseLoop{kc, kf, p, q, q - p + (half ? 2 : 1) * kf - kc};
} catch (Code code) {
    return std::unexpected(Failure(code, "j1.phase_loop"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.phase_loop"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.phase_loop"));
}
Result<PhaseLoop> compare_phase_loop(StepMultipliers a, StepMultipliers b,
                                     const std::stop_token& stop) noexcept {
    return phase_loop(a, b, true, stop);
}
Result<PhaseLoop> compare_duration_loop(StepMultipliers a, StepMultipliers b,
                                        const std::stop_token& stop) noexcept {
    return phase_loop(a, b, false, stop);
}
Result<CheckedRates> with_rates(Result<PairCheck>&& checked,
                                const boost::multiprecision::cpp_rational& step,
                                const std::stop_token& stop) noexcept {
    if (!checked)
        return std::unexpected(checked.error());
    auto rates = multiplier_rates(checked->eigenvalue, step, stop);
    if (!rates)
        return std::unexpected(rates.error());
    return CheckedRates{std::move(*checked), std::move(*rates)};
}
} // namespace uvlas::numeric
