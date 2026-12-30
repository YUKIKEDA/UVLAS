#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_rank_detail.hpp"

#include <algorithm>
namespace uvlas::structure::rank_detail {
namespace mp = boost::multiprecision;
template <unsigned Bits>
using Fixed = mp::number<mp::cpp_int_backend<Bits, Bits, mp::signed_magnitude, mp::checked, void>,
                         mp::et_off>;
using Int = Fixed<1536>;
using Wide = Fixed<8192>;
struct Term {
    unsigned row;
    Int value;
};
struct Matrix {
    numeric::Array<Int> row_scale, scale;
    numeric::Array<numeric::Array<Term>> columns;
    unsigned selectable;
};
// Avoid wide temporaries in fixed-backend multiplication. Accumulate
// absolute partial products; shift only while another digit remains.
template <class Z>
Z product(Z a, Z b, Work& work) {
    const bool negative = (a < 0) != (b < 0);
    if (a < 0)
        a = -a;
    if (b < 0)
        b = -b;
    if (a < b)
        std::swap(a, b);
    Z sum = 0;
    using Limb = mp::limb_type;
    constexpr unsigned bits = std::numeric_limits<Limb>::digits;
    while (b != 0) {
        work.charge(1 + mp::msb(a) / bits);
        const auto digit = static_cast<Limb>(b & std::numeric_limits<Limb>::max());
        sum += a * digit;
        b >>= bits;
        if (b != 0)
            a <<= bits;
    }
    return negative ? -sum : sum;
}
template <class Z>
Z exact(const Z& a, const Z& b, Work& work) {
    work.charge(std::uint64_t{a.backend().size()} * b.backend().size());
    if (b == 0 || a % b != 0)
        throw Code::RankUnresolved;
    return a / b;
}
template <class Z>
void include(Z& scale, const Z& denominator, Work& work) {
    if (denominator == 1)
        return;
    scale = product(exact(scale, gcd(scale, denominator), work), denominator, work);
}
void certify(const Matrix&, PgRankData&, Work&);
} // namespace uvlas::structure::rank_detail
