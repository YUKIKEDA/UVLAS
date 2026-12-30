#pragma once
#include "structure/pg_chart_detail.hpp"
#include "structure/pg_history.hpp"

#include <string>
namespace uvlas::structure::shell::history_detail {
using namespace chart_detail;
using Bytes = std::span<const unsigned char>;
using Z = boost::multiprecision::cpp_int;
constexpr auto corrupt = Code::CheckpointCorrupt;
constexpr auto incompatible = Code::CheckpointIncompatible;
constexpr auto limit = Code::ResourceExceeded;

inline void require(bool ok, Code code = corrupt) {
    if (!ok)
        throw code;
}
inline PgTraceId checksum(Bytes bytes, Work& work) {
    boost::hash2::sha2_256 hash;
    while (!bytes.empty()) {
        const auto part = bytes.first(std::min<std::size_t>(bytes.size(), 65536));
        work.charge(part.size());
        hash.update(part.data(), part.size());
        bytes = bytes.subspan(part.size());
    }
    PgTraceId result{};
    std::ranges::copy(hash.result(), result.begin());
    return result;
}

// Internal v1. All words and frame lengths are little endian u64. Rationals
// are reduced signed numerator and positive denominator in decimal ASCII.
struct Writer {
    Work& work;
    Size remaining;
    PlateBytes* dst;
    void raw(Bytes value) {
        require(value.size() <= remaining, limit);
        remaining -= value.size();
        work.charge(value.size());
        if (dst)
            dst->insert(dst->end(), value.begin(), value.end());
    }
    void word(Size v) {
        std::array<unsigned char, 8> b{};
        for (auto& x : b) {
            x = static_cast<unsigned char>(v & 255U);
            v >>= 8;
        }
        raw(b);
    }
    void integer(const std::string& s) {
        word(s.size());
        raw({reinterpret_cast<const unsigned char*>(s.data()), s.size()});
    }
    void scalar(const Q& x) {
        work.check(x);
        integer(numerator(x).str());
        integer(denominator(x).str());
    }
    void values(const PgValues& x) {
        for (const auto& v : x)
            for (const auto& q : v)
                scalar(q);
    }
};

struct Reader {
    Work& work;
    Bytes bytes;
    Bytes raw(Size n) {
        require(n <= bytes.size());
        work.charge(n);
        auto part = bytes.first(n);
        bytes = bytes.subspan(n);
        return part;
    }
    Size word() {
        auto s = raw(8);
        Size v = 0;
        for (auto i = s.size(); i > 0; --i)
            v = (v << 8) | s[i - 1];
        return v;
    }
    Z integer() {
        auto digits = raw(word());
        require(!digits.empty());
        const bool negative = digits.front() == '-';
        if (negative)
            digits = digits.subspan(1);
        require(!digits.empty() && (digits.front() != '0' || (!negative && digits.size() == 1)));
        require(digits.size() <= work.cap.integer_bits, limit);
        Z x = 0;
        // 10^19 and every unsigned 19-digit group fit in a 64-bit word.
        // Validation visits each character. The large integer is traversed
        // only once per group for each of the two arithmetic operations.
        while (!digits.empty()) {
            const auto part = digits.first(std::min<std::size_t>(19, digits.size()));
            std::uint64_t value = 0, scale = 1;
            work.charge(part.size());
            for (auto c : part) {
                require(c >= '0' && c <= '9');
                value = 10 * value + (c - '0');
                scale *= 10;
            }
            work.charge(x == 0 ? 1 : 1 + boost::multiprecision::msb(x) / 64);
            x *= scale;
            work.charge(x == 0 ? 1 : 1 + boost::multiprecision::msb(x) / 64);
            x += value;
            require(x == 0 || boost::multiprecision::msb(x) < work.cap.integer_bits, limit);
            digits = digits.subspan(part.size());
        }
        return negative ? -x : x;
    }
    Q scalar() {
        const Z a = integer(), b = integer();
        require(b > 0);
        const Q x(a, b);
        require(numerator(x) == a && denominator(x) == b);
        return x;
    }
    PgValues values(Size n) {
        storage<PgTriple>(work, n, 3);
        PgValues result(n);
        for (auto& v : result)
            for (auto& x : v)
                x = scalar();
        return result;
    }
    void verify(const PgValues& values) {
        for (const auto& v : values)
            for (const auto& x : v)
                require(scalar() == x);
    }
};

} // namespace uvlas::structure::shell::history_detail
