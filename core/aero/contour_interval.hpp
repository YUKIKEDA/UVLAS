#pragma once
#include "aero/induction.hpp"

#include <algorithm>
#include <cfenv>
#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace uvlas::aero::detail::contour {
using numeric::Code;
inline void require(bool condition, Code error = Code::PrecisionUnresolved) {
    if (!condition)
        throw error;
}
inline void environment() {
    volatile double least = std::numeric_limits<double>::denorm_min();
    volatile double normal = std::numeric_limits<double>::min();
    require(std::fegetround() == FE_TONEAREST && least > 0 && normal * .5 > 0 &&
                least + least > least,
            Code::PrecisionUnsupported);
}
struct Range {
    double lo{}, hi{};
    Range() = default;
    explicit Range(double a) : lo(a), hi(a) {
        require(std::isfinite(a), Code::Nonfinite);
    }
    Range(double a, double b) : lo(a), hi(b) {
        require(std::isfinite(a) && std::isfinite(b) && a <= b);
    }
    bool zero() const {
        return lo == 0 && hi == 0;
    }
    Range operator-() const {
        return {-hi, -lo};
    }
    double magnitude() const {
        return std::max(std::abs(lo), std::abs(hi));
    }
};
inline double up(double x) {
    return std::nextafter(x, std::numeric_limits<double>::infinity());
}
inline Range rounded(double a, double b) {
    return {-up(-a), up(b)};
}
inline Range operator+(Range a, Range b) {
    if (a.zero())
        return b;
    if (b.zero())
        return a;
    return rounded(a.lo + b.lo, a.hi + b.hi);
}
inline Range operator-(Range a, Range b) {
    return a + (-b);
}
inline Range operator*(Range a, Range b) {
    if (a.zero() || b.zero())
        return {};
    auto [lo, hi] = std::minmax({a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi});
    return rounded(lo, hi);
}
inline Range operator/(Range a, Range b) {
    require(b.lo > 0 || b.hi < 0);
    return a * rounded(1 / b.hi, 1 / b.lo);
}
inline Range root(Range a) {
    require(a.lo > 0);
    return rounded(std::sqrt(a.lo), std::sqrt(a.hi));
}
inline Range scalar(numeric::WordPair p) {
    return Range(p.hi) + Range(p.lo);
}
inline Range square(Range a) {
    if (a.zero())
        return {};
    const double h = a.magnitude();
    const double l = std::max({0., a.lo, -a.hi});
    return {std::max(0., -up(-l * l)), up(h * h)};
}
using Vec = std::array<Range, 3>;
inline Vec vector(const Position& x) {
    return {scalar(x[0]), scalar(x[1]), scalar(x[2])};
}
inline Vec operator+(const Vec& a, const Vec& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline Vec operator-(const Vec& a, const Vec& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline Vec operator*(const Vec& a, Range b) {
    return {a[0] * b, a[1] * b, a[2] * b};
}
inline Vec cross(const Vec& a, const Vec& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline Range dot(const Vec& a, const Vec& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline Range norm2(const Vec& a) {
    return square(a[0]) + square(a[1]) + square(a[2]);
}
inline Vec unit(const Vec& a) {
    return a * (Range(1) / root(norm2(a)));
}
inline P1Enclosure enclose(Range a, double width) {
    const auto center = std::midpoint(a.lo, a.hi);
    const double r = a.lo == a.hi ? 0. : up(std::max(center - a.lo, a.hi - center));
    require(std::isfinite(r) && 2 * r <= width);
    return {{center, 0}, r, 0};
}
inline std::array<P1Enclosure, 3> enclose(const Vec& v, double width) {
    return {enclose(v[0], width), enclose(v[1], width), enclose(v[2], width)};
}
// Positive unit filament, oriented from a to b. Use the conjugate
// expression only when the same projection sign is proved at both ends.
inline Vec line(const Vec& edge, const Vec& qa, const Vec& qb, Range a, Range b, Range core2) {
    const auto p = dot(edge, qa), z = dot(edge, qb);
    const auto c = cross(edge, qa);
    const bool outside = (p.lo > 0 && z.lo > 0) || (p.hi < 0 && z.hi < 0);
    const auto i = outside ? (p + z) / (a * b * (p * b + z * a))
                           : (p / a - z / b) / (norm2(c) + core2 * norm2(edge));
    constexpr double circle = 4 * std::numbers::pi;
    return c * (i / rounded(circle, circle));
}
} // namespace uvlas::aero::detail::contour
