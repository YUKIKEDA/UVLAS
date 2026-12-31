#include "numeric/eigenpair.hpp"

#include "numeric/eigenpair_detail.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>
#include <new>
#include <stdexcept>
#include <utility>

namespace uvlas::numeric {
namespace {
using Q = boost::multiprecision::cpp_rational;
void finite(double a) {
    if (!std::isfinite(a))
        throw Code::Nonfinite;
}
Q exact(WordPair w) {
    const auto sum = two_sum(w.hi, w.lo);
    if (!sum)
        throw sum.error();
    return Q(sum->hi) + Q(sum->lo);
}
// Apply EFT to each binary product. Accumulating both the rounded terms
// and all their corrections as rationals avoids loss on cancellation.
Q product(WordPair a, WordPair b) {
    Q result{};
    for (double x : {a.hi, a.lo})
        for (double y : {b.hi, b.lo}) {
            if (x == 0 || y == 0)
                continue;
            const auto term = two_product(x, y);
            if (!term)
                throw term.error();
            result += Q(term->hi) + Q(term->lo);
        }
    return result;
}
Q square(const Q& a) {
    return a * a;
}
Q norm2(const Q& a, const Q& b) {
    return square(a) + square(b);
}
void check(const EigenTolerance& t) {
    finite(t.budget);
    if (t.budget < 0)
        throw Code::InvalidInput;
}
// Monotone comparison against an exact squared quantity. Select the
// least enclosing binary64 value without rounding sqrt or the quotient.
template <class Covers>
double upper(double budget, Covers covers) {
    if (covers(Q(0)))
        return 0;
    if (!covers(Q(budget)))
        throw Code::PrecisionUnresolved;
    std::uint64_t lo = 0, hi = std::bit_cast<std::uint64_t>(budget);
    while (hi - lo > 1) {
        const auto mid = lo + (hi - lo) / 2;
        if (covers(Q(std::bit_cast<double>(mid))))
            hi = mid;
        else
            lo = mid;
    }
    return std::bit_cast<double>(hi);
}
struct Norm {
    Q peak{}, sum{};
    std::size_t pivot{};
    void add(std::size_t i, const Q& magnitude2, std::uint64_t bits) {
        if (magnitude2 > peak) {
            peak = magnitude2;
            pivot = i;
        }
        sum += magnitude2;
        if (sum != 0 && (boost::multiprecision::msb(numerator(sum)) >= bits ||
                         boost::multiprecision::msb(denominator(sum)) >= bits))
            throw Code::ResourceExceeded;
    }
    double qualify(std::span<const Multiplier> vector, double budget) const {
        if (peak == 0)
            throw Code::PrecisionUnresolved;
        const auto& z = vector[pivot];
        if (exact(z.real) <= 0 || exact(z.imag) != 0)
            throw Failure(Code::PrecisionUnresolved, "eigenpair.phase");
        return upper(budget, [&](const Q& t) {
            return sum <= square(1 + t) && (t >= 1 || sum >= square(1 - t));
        });
    }
};
Q row_scale(PairSide side, double d) {
    finite(d);
    if (d <= 0)
        throw Code::InvalidInput;
    return side == PairSide::Right ? Q(1) / Q(d) : Q(d);
}
Q lower(const Q& center, double radius) {
    const Q a = abs(center) - Q(radius);
    return a > 0 ? a : Q(0);
}
struct Bounds {
    Q maximum{}, center{}, radius{};
    std::size_t row{};
    std::optional<double> beta;
    // Exact arithmetic over both input words and the returned image
    // eliminates aggregation roundoff. The action uncertainty remains.
    void add(const PairCheck& p, const PairAccuracy& accuracy, std::size_t i,
             const BoundedWord& real, const BoundedWord& imag) {
        const Q a = exact(real.value), b = exact(imag.value);
        const auto [x, y] = p.vector[i];
        auto [l, m] = p.eigenvalue;
        if (p.side == PairSide::Left)
            m = {-m.hi, -m.lo};
        const Q u = product(l, x) - product(m, y), v = product(l, y) + product(m, x);
        const Q numerator2 = norm2(abs(a - u) + Q(real.error), abs(b - v) + Q(imag.error));
        const Q scaled = numerator2 * square(row_scale(p.side, p.diagonal[i]) / Q(p.multiplier));
        if (scaled > maximum) {
            maximum = scaled;
            row = i;
            const Q weight = square(row_scale(p.side, p.diagonal[i]) / Q(p.multiplier));
            center = norm2(a - u, b - v) * weight;
            radius = norm2(Q(real.error), Q(imag.error)) * weight;
        }
        if (!accuracy.backward || numerator2 == 0)
            return;
        // In beta the common physical row and eigenvalue scales cancel.
        // Bound the opaque action from below before adding |lambda phi|.
        const Q image2 = norm2(lower(a, real.error), lower(b, imag.error));
        const Q product2 = norm2(u, v);
        auto covers = [&](const Q& t) {
            const Q t2 = square(t);
            const Q excess = numerator2 - t2 * (image2 + product2);
            return excess <= 0 || square(excess) <= 4 * square(t2) * image2 * product2;
        };
        if (!covers(Q(*beta)))
            beta = upper(accuracy.backward->budget, covers);
    }
};
template <class Pair, class Inspect>
Norm measure(const Pair& p, std::uint64_t bits, const Inspect& inspect) {
    Norm norm;
    const auto n = p.vector.size();
    for (std::size_t i = 0; i < n; ++i) {
        inspect();
        const Q weight = row_scale(p.side, p.diagonal[i]);
        norm.add(i, norm2(exact(p.vector[i].real), exact(p.vector[i].imag)) * square(weight), bits);
    }
    return norm;
}
} // namespace

void pair_detail::verify_normalization(const PairCheck& p, std::uint64_t bits,
                                       const std::stop_token& stop) {
    if (p.vector.size() != p.diagonal.size())
        throw Code::CheckpointCorrupt;
    const auto norm = measure(p, bits, [&] {
        if (stop.stop_requested())
            throw Code::Cancelled;
    });
    if (norm.pivot != p.pivot ||
        norm.qualify(p.vector, p.requested.normalization.budget) != p.normalization_upper)
        throw Code::CheckpointCorrupt;
}

Result<PairCheck> check_eigenpair(const PhysicalAction& op, const PhysicalPair& p,
                                  PairAccuracy accuracy, PairLimits limits, ActionQuota& quota,
                                  const std::stop_token& stop) noexcept try {
    if (limits.residual)
        limits.residual->reset();
    const auto n = p.vector.size();
    auto inspect = [&] {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (op.stamp() != p.stamp)
            throw Code::StaleGeneration;
    };
    inspect();
    if (!n || p.diagonal.size() != n || op.order() != n ||
        (p.side != PairSide::Right && p.side != PairSide::Left))
        throw Code::InvalidInput;
    if (!op.supports_two_word(p.side))
        throw Code::PrecisionUnsupported;
    check(accuracy.residual);
    check(accuracy.normalization);
    if (accuracy.backward)
        check(*accuracy.backward);
    finite(p.multiplier);
    if (p.multiplier <= 0 || accuracy.residual.budget > 1e-10)
        throw Code::InvalidInput;
    (void)exact(p.eigenvalue.real);
    (void)exact(p.eigenvalue.imag);
    constexpr auto bytes =
        sizeof(Multiplier) + sizeof(double) + sizeof(WordPair) + 2 * sizeof(BoundedWord);
    if (n > limits.order || n > limits.bytes / bytes || quota.used > quota.allowed ||
        quota.allowed - quota.used < 2)
        throw Code::ResourceExceeded;
    const auto norm = measure(p, limits.norm_bits, inspect);
    const double normalization = norm.qualify(p.vector, accuracy.normalization.budget);
    PairCheck result{p.stamp,
                     p.side,
                     p.eigenvalue,
                     {p.vector.begin(), p.vector.end()},
                     {p.diagonal.begin(), p.diagonal.end()},
                     p.multiplier,
                     accuracy,
                     norm.pivot,
                     0,
                     normalization,
                     {},
                     0};
    const double nan = std::numeric_limits<double>::quiet_NaN();
    std::vector<WordPair> input(n);
    std::vector<BoundedWord> real(n, {{nan, nan}, nan}), imag(n, {{nan, nan}, nan});
    auto run = [&](std::span<BoundedWord> out, bool imaginary) {
        for (std::size_t i = 0; i < n; ++i)
            input[i] = imaginary ? result.vector[i].imag : result.vector[i].real;
        inspect();
        if (quota.used >= quota.allowed)
            throw Code::ResourceExceeded;
        ++quota.used;
        ++result.actions;
        const auto ok = op.apply(p.side, input, out, stop);
        if (!ok)
            throw ok.error();
        inspect();
        for (const auto& v : out) {
            finite(v.value.hi);
            finite(v.value.lo);
            finite(v.error);
            if (v.error < 0)
                throw Code::InvalidInput;
        }
    };
    run(real, false);
    run(imag, true);
    Bounds bounds;
    if (accuracy.backward)
        bounds.beta = 0;
    for (std::size_t i = 0; i < n; ++i) {
        inspect();
        bounds.add(result, accuracy, i, real[i], imag[i]);
    }
    if (limits.residual) {
        const auto enclose = [&](const Q& squared) {
            return upper(std::numeric_limits<double>::max(),
                         [&](const Q& t) { return squared <= square(t) * norm.peak; });
        };
        const ResidualCheck report{bounds.row, enclose(bounds.center), enclose(bounds.radius),
                                   enclose(bounds.maximum), accuracy.residual.budget};
        inspect();
        *limits.residual = report;
    }
    if (bounds.maximum > square(Q(accuracy.residual.budget)) * norm.peak) {
        Failure failure(Code::PrecisionUnresolved, "eigenpair.check");
        failure.id = PhysicalId{accuracy.residual.observation};
        if (std::in_range<Index>(bounds.row))
            failure.component = static_cast<Index>(bounds.row);
        throw failure;
    }
    result.residual_upper = upper(accuracy.residual.budget, [&](const Q& t) {
        return bounds.maximum <= square(t) * norm.peak;
    });
    result.backward_upper = bounds.beta;
    inspect();
    return result;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (Code c) {
    return std::unexpected(Failure(c, "eigenpair.check"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigenpair.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "eigenpair.size"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "eigenpair.arithmetic"));
}
} // namespace uvlas::numeric
