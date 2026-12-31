#include "numeric/subspace_angle.hpp"

#include "numeric/mass_detail.hpp"
#include "numeric/multiplier_rates.hpp"

#include <algorithm>
#include <limits>
#include <new>
#include <stdexcept>

namespace uvlas::numeric {
namespace {
using namespace mass_detail;
using Z = boost::multiprecision::cpp_int;
using Matrix = std::vector<Q>;
// Enclose sin(x)/x by summing outward on the grid 2^-192. On [0,2]
// the first omitted term after j=39 is <=4^40/81! < 2^-192.
RateInterval sine_square(const Q& x, Work& work) {
    if (x < 0 || x > 2)
        throw Code::InvalidInput;
    const Z unit = Z(1) << 192;
    const Q square = x * x;
    const Z n = numerator(square) * unit, d = denominator(square);
    const Z down = n / d, up = (n + d - 1) / d;
    Z a = unit, b = unit, l = unit, h = unit;
    for (unsigned j = 1; j < 40; ++j) {
        work.charge();
        const Z den = unit * (2 * j) * (2 * j + 1);
        l = l * down / den;
        h = (h * up + den - 1) / den;
        if (j % 2) {
            a -= h;
            b -= l;
        } else {
            a += l;
            b += h;
        }
    }
    if (a < 1)
        throw Code::PrecisionUnresolved;
    const Q low = x * Q(a - 1, unit), high = x * Q(b + 1, unit);
    return {low * low, high * high};
}
RateInterval threshold(const AngleLimit& angle, Work& work) {
    const auto& x = angle.magnitude;
    if (x < 0 || (angle.unit != AngularUnit::Degrees && angle.unit != AngularUnit::Radians))
        throw Code::InvalidInput;
    if (!x)
        return {};
    const bool degree = angle.unit == AngularUnit::Degrees;
    if (degree) {
        if (x >= 90)
            return {1, 1};
        if (x == 30 || x == 45 || x == 60) {
            const Q t = x == 30 ? Q(1, 4) : x == 45 ? Q(1, 2) : Q(3, 4);
            return {t, t};
        }
    }
    const auto cut = multiplier_rates({{-1, 0}, {0, 0}}, 1, work.stop);
    if (!cut)
        throw cut.error();
    const auto& pi = cut->principal->angular_frequency;
    if (!degree && 2 * x >= pi.upper)
        return {1, 1};
    const Q low = degree ? Q(x * pi.lower / 180) : x;
    const Q high = degree ? Q(x * pi.upper / 180) : x;
    // The cap is monotone after clipping the principal angle to pi/2.
    const auto lower = sine_square(std::min(low, Q(pi.lower / 2)), work).lower;
    const auto upper = 2 * high >= pi.lower ? Q(1) : std::min(Q(1), sine_square(high, work).upper);
    return {lower, upper};
}
enum class Sign { Positive, Singular, Indefinite };
// On exact symmetric data a zero pivot is admissible only for a zero
// trailing column. Stop after the requested leading Schur complement.
Sign eliminate(Matrix& m, std::size_t n, std::size_t pivots, const Products& p) {
    auto state = Sign::Positive;
    for (std::size_t k = 0; k < pivots; ++k) {
        p.work.charge();
        const auto& pivot = m[k * n + k];
        if (pivot < 0)
            return Sign::Indefinite;
        if (!pivot)
            state = Sign::Singular;
        for (std::size_t i = k + 1; i < n; ++i) {
            p.work.charge();
            if (!m[i * n + k])
                continue;
            if (!pivot)
                return Sign::Indefinite;
            const Q factor = m[i * n + k] / pivot;
            p.check(factor);
            for (std::size_t j = k + 1; j <= i; ++j) {
                p.work.charge();
                auto& value = m[i * n + j];
                value -= factor * m[j * n + k];
                p.check(value);
            }
        }
    }
    return state;
}
// Off-diagonal rationals can have thousands of bits even for a two-mode
// cluster. Certify strict decisions by ordering the exact joint Gram
// between two dyadic matrices. Keep the exact path for boundary cases.
std::optional<AngleDecision> bounded(const Matrix& gram, Matrix& scratch, std::size_t d,
                                     const Products& p, const RateInterval& tolerance,
                                     std::uint64_t bytes) {
    const auto m = d / 2;
    // Two extra joint matrices, besides the original 24 n^2 entries.
    const auto allowance = bytes / (m / 2) / (m / 2) / 56;
    if (p.bits < 4096 || allowance < sizeof(Q) || (p.bits + 63) / 64 > (allowance - sizeof(Q)) / 64)
        return {};
    Q peak{};
    for (const auto& x : gram) {
        p.work.charge();
        if (abs(x) > peak)
            peak = abs(x);
    }
    if (!peak)
        return {};
    // Scale by a common positive power of two so entries are < 2^256.
    const auto top = boost::multiprecision::msb(numerator(peak));
    const auto bottom = boost::multiprecision::msb(denominator(peak));
    const auto exponent = std::uint64_t{255} + bottom;
    if (exponent >= top && exponent - top >= p.bits)
        return {};
    const Q scale = exponent >= top ? Q(Z(1) << (exponent - top)) : Q(1, Z(1) << (top - exponent));
    Matrix lo(d * d), hi(d * d);
    auto rounded = [&](const Q& x) -> Q {
        const Q y = x * scale;
        return Z(numerator(y) / denominator(y));
    };
    // Entrywise truncation error < 1 implies spectral norm < d.
    for (std::size_t i = 0; i < d; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            p.work.charge();
            const auto a = rounded(gram[i * d + j]);
            lo[i * d + j] = a - (i == j ? d : 0);
            hi[i * d + j] = a + (i == j ? d : 0);
        }
    // A positive lower joint bound proves full rank on both sides.
    if (eliminate(lo, d, m, p) != Sign::Positive)
        return {};
    auto copy_residual = [&](const Matrix& a) {
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                p.work.charge();
                scratch[i * m + j] = a[(i + m) * d + j + m];
            }
    };
    copy_residual(lo);
    if (eliminate(scratch, m, m, p) != Sign::Positive)
        return {};
    if (eliminate(hi, d, m, p) != Sign::Positive)
        throw Code::PrecisionUnresolved;
    // Minimization over the left coefficients preserves matrix order:
    // R_lo <= R <= R_hi. Use opposite endpoints for t B and R.
    auto test = [&](const Q& t, const Matrix& residual, bool lower) {
        copy_residual(residual);
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                p.work.charge();
                Q b = rounded(gram[(i + m) * d + j + m]);
                if (i == j)
                    b += lower ? -Q(d) : Q(d);
                auto& x = scratch[i * m + j];
                x = t * b - x;
                p.check(x);
            }
        return eliminate(scratch, m, m, p);
    };
    if (test(tolerance.lower, hi, true) != Sign::Indefinite)
        return AngleDecision::Within;
    if (test(tolerance.upper, lo, false) == Sign::Indefinite)
        return AngleDecision::Exceeds;
    return {};
}
} // namespace
Result<AngleDecision> subspace_angle(std::span<const MassField> previous,
                                     std::span<const MassField> current, const AngleLimit& angle,
                                     SubspaceLimits limits, const std::stop_token& stop) noexcept
    try {
    Work work{stop, limits.search.actions};
    work.charge(0);
    const auto n = previous.size();
    if (!n || previous.front().real.empty())
        throw Code::InvalidInput;
    if (n != current.size())
        throw Code::EigenCoverageUnresolved;
    if (n > limits.search.roots || n > std::numeric_limits<std::size_t>::max() / n / 16 ||
        !limits.bits || limits.bits > std::numeric_limits<std::uint64_t>::max() - 63)
        throw Code::ResourceExceeded;
    // One realified joint Gram matrix, the right Gram and one scratch copy.
    const auto bytes = limits.matrix_bytes / n / n / 24;
    if (bytes < sizeof(Q) || (limits.bits + 63) / 64 > (bytes - sizeof(Q)) / 64)
        throw Code::ResourceExceeded;
    const Products p{work, previous.front().real.size(), limits.bits};
    p.validate(previous, current);
    p.check(angle.magnitude);
    const auto tolerance = threshold(angle, work);
    p.check(tolerance.lower);
    p.check(tolerance.upper);
    const auto m = 2 * n, d = 2 * m;
    work.charge(d * d);
    Matrix gram(d * d);
    auto mode = [&](std::size_t i) -> const MassField& {
        return i < n ? previous[i] : current[i - n];
    };
    // Each complex entry a+ib becomes [[a,-b],[b,a]].
    for (std::size_t i = 0; i < m; ++i)
        for (std::size_t j = 0; j < m; ++j) {
            auto [a, b] = p.dot(mode(i), mode(j));
            gram[2 * i * d + 2 * j] = gram[(2 * i + 1) * d + 2 * j + 1] = a;
            gram[2 * i * d + 2 * j + 1] = -b;
            gram[(2 * i + 1) * d + 2 * j] = b;
        }
    Matrix right(m * m), scratch(m * m);
    bool wide = false;
    for (std::size_t i = 0; i < d; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            work.charge();
            if (gram[i * d + j] != gram[j * d + i])
                throw Code::InvalidInput;
            wide |= boost::multiprecision::msb(denominator(gram[i * d + j])) >= p.bits / d;
            if (j >= m)
                right[(i - m) * m + j - m] = gram[i * d + j];
        }
    if (wide) {
        try {
            if (auto answer = bounded(gram, scratch, d, p, tolerance, limits.matrix_bytes))
                return *answer;
        } catch (Code code) {
            // The scaled proof may need wider words than exact elimination
            // for a tiny threshold. Never refund the work already charged.
            if (code != Code::ResourceExceeded || !work.remaining)
                throw;
        }
    }
    scratch = right;
    auto left_sign = eliminate(gram, d, m, p), right_sign = eliminate(scratch, m, m, p);
    if (left_sign == Sign::Indefinite || right_sign == Sign::Indefinite)
        throw Code::InvalidInput;
    if (left_sign != Sign::Positive || right_sign != Sign::Positive)
        return AngleDecision::RankDeficient;
    // R = B-C* A^-1 C. The largest squared sine is <= t iff tB-R is PSD.
    auto test = [&](const Q& t, bool residual) {
        for (std::size_t i = 0; i < m; ++i)
            for (std::size_t j = 0; j <= i; ++j) {
                work.charge();
                auto& x = scratch[i * m + j];
                x = gram[(i + m) * d + j + m];
                if (!residual)
                    x = t * right[i * m + j] - x;
                p.check(x);
            }
        return eliminate(scratch, m, m, p) != Sign::Indefinite;
    };
    if (!test(0, true))
        throw Code::InvalidInput;
    if (test(tolerance.lower, false))
        return AngleDecision::Within;
    if (tolerance.lower == tolerance.upper || !test(tolerance.upper, false))
        return AngleDecision::Exceeds;
    return AngleDecision::Unresolved;
} catch (const Failure& e) {
    return std::unexpected(e);
} catch (Code code) {
    return std::unexpected(Failure(code, "eigen.subspace_angle"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.subspace_angle"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigen.subspace_angle"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "eigen.subspace_angle"));
}
} // namespace uvlas::numeric
