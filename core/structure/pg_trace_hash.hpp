#pragma once
#include "structure/pg_trace_detail.hpp"

#include <boost/hash2/sha2.hpp>
namespace uvlas::structure::trace_detail {
struct Identity {
    Work& work;
    boost::hash2::sha2_256 hash;
    void word(Size x) {
        work.charge();
        std::array<unsigned char, 8> bytes{};
        for (unsigned i = 0; i < 8; ++i)
            bytes[7 - i] = static_cast<unsigned char>(x >> (8 * i));
        hash.update(bytes.data(), bytes.size());
    }
    template <class Integer>
    void integer(const Integer& x) {
        const auto& limb_storage = x.backend();
        word(x < 0 ? 1 : 0);
        if (x == 0) {
            word(0);
            return;
        }
        const auto size = boost::multiprecision::msb(abs(x)) / 8 + 1;
        word(size);
        work.charge(size);
        constexpr unsigned limb_bytes = sizeof(boost::multiprecision::limb_type);
        for (auto i = size; i > 0; --i) {
            const auto j = i - 1;
            const auto octet = static_cast<unsigned char>(limb_storage.limbs()[j / limb_bytes] >>
                                                          (8 * (j % limb_bytes)));
            hash.update(&octet, 1);
        }
    }
    void rational(const Q& x) {
        work.check(x);
        integer(numerator(x));
        integer(denominator(x));
    }
};
PgTraceId identity(const PgTraceSide&, Work&);
} // namespace uvlas::structure::trace_detail
