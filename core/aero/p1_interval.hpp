#pragma once

#include "aero/exact.hpp"
#include "aero/induction.hpp"

namespace uvlas::aero::detail::p1 {
using Mantissa = boost::multiprecision::number<boost::multiprecision::cpp_int_backend<
    1024, 1024, boost::multiprecision::signed_magnitude, boost::multiprecision::checked, void>>;

// Nonzero signed mantissas have exactly 256 bits in magnitude. Arithmetic
// leaves ample exponent headroom for aligning, multiplying and dividing.
struct Endpoint {
    Mantissa m{};
    int e{};
    [[nodiscard]] Endpoint operator-() const {
        return {-m, e};
    }
    [[nodiscard]] bool operator<(const Endpoint& b) const;
};
struct Interval {
    Endpoint low{}, high{};
    Interval() = default;
    explicit Interval(int value);
    Interval(Endpoint a, Endpoint b) : low(a), high(b) {}
    [[nodiscard]] Interval operator-() const {
        return {-high, -low};
    }
};
Interval operator+(const Interval&, const Interval&);
Interval operator-(const Interval&, const Interval&);
Interval operator*(const Interval&, const Interval&);
Interval operator/(const Interval&, const Interval&);
Interval from_grid(const Integer&, int power);
Interval from_enclosure(const P1Enclosure&);
Interval multiply_enclosure(const P1Enclosure&, const Interval&);
Interval absolute(const Interval&);
Interval square_root(const Interval&, std::stop_token);
Interval pi(std::stop_token);
Interval ln_two(std::stop_token);
Interval log_one_plus(const Interval&, const Interval& ln2, std::stop_token);
Interval angle(const Interval& y, const Interval& x, const Interval& pi_value, std::stop_token);
P1Enclosure enclose(const Interval&, const Interval& scale, P1Precision, double width);
inline void check(std::stop_token stop) {
    if (stop.stop_requested())
        throw numeric::Code::Cancelled;
}
} // namespace uvlas::aero::detail::p1
