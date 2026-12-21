#pragma once
#include "aero/p1_interval.hpp"

#include <cmath>
namespace uvlas::aero::detail::p1vector {
using numeric::Code;
using numeric::WordPair;
using p1::Interval;
using V = std::array<Interval, 3>;
inline void require(bool ok, Code c = Code::InvalidInput) {
    if (!ok)
        throw c;
}
inline Interval scalar(WordPair x) {
    require(std::isfinite(x.hi) && std::isfinite(x.lo), Code::Nonfinite);
    return p1::from_grid(exact(x), -2148);
}
inline Interval scalar(double x) {
    return scalar(WordPair{x, 0});
}
inline Interval recover(const P1Enclosure& x) {
    const auto c = p1::from_grid(exact(x.center), x.exponent - 2148);
    const auto r = p1::from_grid(decode(x.radius), x.exponent - 2148);
    return {(c - r).low, (c + r).high};
}
inline V vector(const Position& x) {
    return {scalar(x[0]), scalar(x[1]), scalar(x[2])};
}
inline V operator+(const V& a, const V& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
inline V operator-(const V& a, const V& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline V operator*(const V& a, const Interval& b) {
    return {a[0] * b, a[1] * b, a[2] * b};
}
inline V cross(const V& a, const V& b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
inline Interval dot(const V& a, const V& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline double project(const P1Enclosure& value, double tolerance) {
    const double x = std::ldexp(value.center.hi + value.center.lo, value.exponent);
    require(std::isfinite(x), Code::PrecisionUnresolved);
    const auto deviation = absolute(recover(value) - scalar(x));
    require(!(scalar(tolerance).low < deviation.high), Code::PrecisionUnresolved);
    return x;
}
} // namespace uvlas::aero::detail::p1vector
