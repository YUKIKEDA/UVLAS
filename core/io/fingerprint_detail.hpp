#pragma once
#include "io/checkpoint_fields.hpp"
#include "io/j1_fingerprints.hpp"
#include "structure/pg_trace_hash.hpp"

#include <algorithm>
#include <bit>
#include <cmath>

namespace uvlas::io::fingerprint_detail {
using namespace checkpoint_detail;
using namespace structure;
using numeric::Code;
using U = std::uint64_t;
namespace j1 = coupled::j1;
using Text = std::string_view;
inline void require(bool ok) {
    if (!ok)
        throw Code::InvalidInput;
}
// Stream each versioned record into its own digest. The SI table has its own
// canonical record and enters the outer frame directly.
struct Fields {
    trace_detail::Work& work;
    boost::hash2::sha2_256 hash{};
    void put(const void* data, U count) {
        work.reserve<unsigned char>(count);
        work.charge(count);
        hash.update(data, count);
    }
    void text(Text t) {
        put(t.data(), t.size());
    }
    void id(const PgTraceId& d) {
        put(d.data(), d.size());
    }
    void word(U v) {
        std::array<unsigned char, 8> bytes{};
        for (auto& b : bytes) {
            b = static_cast<unsigned char>(v & 255U);
            v >>= 8;
        }
        put(bytes.data(), bytes.size());
    }
    void frame(Text value) {
        word(value.size());
        text(value);
    }
    void scalar(const Rational& q) {
        work.check(q);
        frame(numerator(q).str());
        frame(denominator(q).str());
    }
    void law(const shell::Scalar& x) {
        if (!isfinite(x))
            throw Code::Nonfinite;
        int exponent = 0;
        const auto fraction = frexp(x, &exponent);
        word(static_cast<U>(exponent));
        scalar(Rational(fraction));
    }
    void real(double x) {
        if (!std::isfinite(x))
            throw Code::Nonfinite;
        word(std::bit_cast<U>(x));
    }
    void pair(numeric::WordPair v) {
        real(v.hi);
        real(v.lo);
    }
    void point(const aero::Position& v) {
        for (auto x : v)
            pair(x);
    }
    void rows(PgChartInput input, const PgTraceId& chart, U n) {
        require(input.id == chart && input.values.size() == n);
        word(n);
        word(3);
        for (const auto& row : input.values)
            for (const auto& q : row)
                scalar(q);
    }
    void precision(const j1::TransientLimits& t) {
        const auto& g = t.flow.growth;
        const auto& s = g.scatter;
        const auto& c = t.mapping.conversion;
        word(t.projection ? 256 : 0);
        scalar(c.metres);
        scalar(c.speed);
        scalar(c.tangent);
        scalar(c.coefficient);
        require(s.local.precision == aero::detail::P1Precision::TwoWord ||
                s.local.precision == aero::detail::P1Precision::Binary64);
        word(s.local.precision == aero::detail::P1Precision::TwoWord ? 1 : 0);
        for (auto x :
             {s.local.basis_width, s.local.derivative_width, s.velocity, s.jvp, s.point_dual,
              s.strength_dual, s.radius_dual, g.velocity_width, g.birth_width, g.history_width,
              g.birth_tolerance, g.history_tolerance, t.flow.matrix_absolute, t.flow.velocity_scale,
              t.flow.output_width, t.tangent_residual_scale})
            real(x);
        scalar(t.value.original);
        scalar(t.value.reduced);
        scalar(t.derivative.original);
        scalar(t.derivative.reduced);
    }
};
template <class Write>
SourceDigest group(trace_detail::Work& work, Group g, Text key, Write emit,
                   const J1Requirements* requirements = nullptr, const StaticInput* input = nullptr,
                   RequirementLimits cap = {}) {
    Fields out{work};
    out.text(key);
    emit(out);
    const auto digest = out.hash.result();
    const Record record{key, Text(reinterpret_cast<const char*>(digest.data()), digest.size())};
    if (requirements || input) {
        require(g == Group::Precision);
        auto limits = input ? cap : requirements->limits;
        limits.bytes = std::min(limits.bytes, work.cap.bytes - work.bytes);
        const auto table = input ? si_requirements(*input, limits, work.stop)
                                 : si_requirements(requirements->catalog, requirements->rows,
                                                   requirements->tokens, limits, work.stop);
        if (!table)
            throw table.error();
        work.reserve<unsigned char>(table->size());
        work.charge(table->size());
        const std::array<Record, 2> records{record, Record{si_key, *table}};
        const auto versioned = frame_group(g, 2, records, {2, 256 + table->size()}, work.stop);
        if (!versioned)
            throw versioned.error();
        return *versioned;
    }
    const auto result =
        frame_group(g, g == Group::Version ? 4 : 1, std::span(&record, 1), {1, 256}, work.stop);
    if (!result)
        throw result.error();
    return *result;
}
} // namespace uvlas::io::fingerprint_detail
