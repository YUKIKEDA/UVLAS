#pragma once

#include "aero/local_geometry_bounds_private.hpp"
#include "aero/p1_interval_private.hpp"
#include "aero/p1_shared_kernel.hpp"
#include "structure/exact_polynomial_detail.hpp"

#include <limits>
#include <uvlas/io/si_case.hpp>

namespace uvlas::coupling::detail::case_pg_intervals {
namespace a = aero::detail;
namespace m = a::p1;

inline m::Interval rational(const structure::ExactRational& value, std::uint64_t limit,
                            m::Work& work) {
    work.step();
    constexpr auto storage = std::numeric_limits<a::ExactInteger>::digits;
    if (value.numerator_bits() > limit || value.denominator_bits() > limit ||
        value.numerator_bits() > storage || value.denominator_bits() > storage)
        throw m::ArithmeticFailure{core::FailureCode::ResourceExceeded};
    if (value.sign() == 0)
        return m::integer(0);

    using n = structure::detail::IntegerBackend;
    const auto assemble = [&](const n& source) {
        a::ExactInteger result = 0;
        for (std::size_t i = source.size(); i > 0;) {
            work.step();
            --i;
            result <<= n::limb_bits;
            result += source.limbs()[i];
        }
        return source.sign() ? -result : result;
    };
    const auto& rep = structure::detail::ExactFactory::value(value).backend();
    return m::divide(m::exact(assemble(rep.num()), 0), m::exact(assemble(rep.denom()), 0), work);
}

inline m::Interval interval(const io::SiEnclosure& value, m::Work& work) {
    return std::visit(
        [&](const auto& word) {
            m::Interval centre;
            if constexpr (std::is_same_v<std::remove_cvref_t<decltype(word)>, io::ScaledBinary64>)
                centre = a::decode_p1_word(word.center);
            else
                centre = m::add(a::decode_p1_word(word.high), a::decode_p1_word(word.low), work);
            const auto exponent = m::exponent(word.exponent2);
            const auto radius = a::decode_p1_word(word.radius);
            const auto lower = m::scale(m::subtract(centre, radius, work), exponent);
            const auto upper = m::scale(m::add(centre, radius, work), exponent);
            return m::Interval{lower.lower, upper.upper};
        },
        value);
}

} // namespace uvlas::coupling::detail::case_pg_intervals
