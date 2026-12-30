#include "structure/pg_volume_gram.hpp"

#include "numeric/owned_array.hpp"
#include "structure/pg_quadrature.hpp"

#include <algorithm>
#include <limits>
#include <utility>
namespace uvlas::structure {
namespace {
namespace mp = boost::multiprecision;
using numeric::Code;
using numeric::Failure;
using Q = Rational;
using Z = numeric::ExactInteger;
using Wide = mp::number<mp::cpp_int_backend<4671, 4671, mp::signed_magnitude, mp::checked, void>,
                        mp::et_off>;
struct Range {
    Wide lo, hi;
};
struct Budget {
    PgGramLimits limits;
    const std::stop_token& stop;
    void charge(std::uint64_t count = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (count > limits.accumulation.actions)
            throw Code::ResourceExceeded;
        limits.accumulation.actions -= count;
    }
    void inspect(const Q& x) {
        charge();
        if (mp::msb(denominator(x)) >= limits.reference.integer_bits ||
            (x != 0 && mp::msb(abs(numerator(x))) >= limits.reference.integer_bits))
            throw Code::ResourceExceeded;
    }
    Wide multiply(const Wide& x, const Wide& y) {
        charge(static_cast<std::uint64_t>(x.backend().size()) * y.backend().size());
        return x * y;
    }
};
Range product(const Range& a, const Range& b, Budget& work) {
    if ((a.lo == 0 && a.hi == 0) || (b.lo == 0 && b.hi == 0))
        return {};
    const auto x = work.multiply(a.lo, b.lo), y = work.multiply(a.lo, b.hi),
               z = work.multiply(a.hi, b.lo), w = work.multiply(a.hi, b.hi);
    return {std::min({x, y, z, w}), std::max({x, y, z, w})};
}
Wide round_grid(const Wide& value, unsigned from, unsigned to, bool upper) {
    const Wide positive = abs(value);
    if (to >= from) {
        const Wide result = positive << (to - from);
        return value < 0 ? -result : result;
    }
    const auto n = from - to;
    Wide result = positive >> n;
    if ((upper != (value < 0)) && (result << n) != positive)
        ++result;
    return value < 0 ? -result : result;
}
PgBound narrow(const Range& x, unsigned from, unsigned to) {
    return {PgUnit(round_grid(x.lo, from, to, false)), PgUnit(round_grid(x.hi, from, to, true))};
}
Range grid(const Q& q, unsigned k, Budget& work) {
    if (q == 0)
        return {};
    work.inspect(q);
    const Z x = abs(numerator(q)) << k, d = denominator(q);
    const Z lo = x / d, hi = lo + (lo * d != x ? 1 : 0);
    if (hi != 0 && mp::msb(hi) >= 1536)
        throw Code::ResourceExceeded;
    return q < 0 ? Range{Wide(-hi), Wide(-lo)} : Range{Wide(lo), Wide(hi)};
}
Range root(const Q& q, unsigned k, Budget& work) {
    work.inspect(q);
    if (q <= 0)
        throw Code::GeometryInvalid;
    const Z x = numerator(q) << (2 * k), d = denominator(q), lo = mp::sqrt(Z(x / d));
    const Z hi = lo + (lo * lo * d == x ? 0 : 1);
    if (mp::msb(hi) >= 1536)
        throw Code::ResourceExceeded;
    return {Wide(lo), Wide(hi)};
}
Range enclose(const PgRadical& x, const Range& radical, unsigned k, Budget& work) {
    const auto a = grid(x.a, k, work);
    if (x.b == 0)
        return a;
    const auto b = product(grid(x.b, k, work), radical, work);
    const auto bounds = narrow(
        {a.lo + round_grid(b.lo, 2 * k, k, false), a.hi + round_grid(b.hi, 2 * k, k, true)}, k, k);
    return {Wide(bounds.lo), Wide(bounds.hi)};
}
bool matches(const PgRankData& r, const PgPartitionData& p) {
    const auto& a = r.graph;
    const auto& b = p.graph;
    return a.n == b.n && a.width == b.width && a.x0 == b.x0 && a.sweep == b.sweep &&
           a.height == b.height && r.domain == p.domain;
}
numeric::Array<PgBound> compute(const PgRank& rank, const PgFrame& frame,
                                const PgPartition& partition, const PgQuadrature& rule,
                                Budget& work) {
    work.charge();
    const auto& p = partition.data();
    const auto& q = rule.data();
    const auto n = rank.data().basis.size();
    if (!matches(rank.data(), p) || p.identity != q.identity || p.volumes.empty() || n == 0 ||
        n > 933 || frame.length <= 0)
        throw Code::InvalidInput;
    const auto k = work.limits.working_bits, t = work.limits.output_bits;
    if (k > 1535 || t > 1535)
        throw Code::ResourceExceeded;
    const auto packed = n * (n + 1) / 2;
    const auto storage =
        sizeof(PgVolumeGram) + packed * (sizeof(Range) + sizeof(PgBound)) + n * sizeof(Range);
    if (storage > work.limits.accumulation.bytes ||
        q.volumes.size() > static_cast<std::size_t>(std::numeric_limits<std::int64_t>::max()))
        throw Code::ResourceExceeded;
    work.charge(packed);
    const auto available = work.limits.accumulation.bytes - storage;
    if (work.limits.reference.integer_bits == 0 ||
        work.limits.reference.integer_bits > available / (2 * n) ||
        (sizeof(PgRadical) + 2 * work.limits.reference.integer_bits) > available / n)
        throw Code::ResourceExceeded;
    numeric::Array<PgRadical> raw(n);
    numeric::Array<Range> sums(packed), values(n);
    work.inspect(frame.length);
    const Q cube = frame.length * frame.length * frame.length;
    std::size_t index = 0;
    for (std::size_t v = 0; v < p.volumes.size(); ++v) {
        if (index >= q.volumes.size() || q.volumes[index].volume != v)
            throw Code::InvalidInput;
        const auto& tri = p.volumes[v];
        for (; index < q.volumes.size() && q.volumes[index].volume == v; ++index) {
            const auto& sample = q.volumes[index];
            if (sample.weight <= 0 || sample.mapped_weight <= 0)
                throw Code::InvalidInput;
            const auto point = detail::pg_value_row(rank, frame, tri, sample.location, raw,
                                                    work.limits.reference, work.stop);
            if (!point)
                throw point.error();
            work.limits.reference.visits -= point->visits;
            const auto radical = root(point->g, k, work);
            const Q scale = sample.mapped_weight / cube;
            const auto measure = enclose(
                {scale * point->determinant.a, scale * point->determinant.b}, radical, k, work);
            if (measure.lo <= 0)
                throw Code::PrecisionUnresolved;
            for (std::size_t j = 0; j < n; ++j) {
                work.charge();
                values[j] = enclose(raw[j], radical, k, work);
            }
            std::size_t pos = 0;
            for (std::size_t j = 0; j < n; ++j) {
                const auto weighted = product(measure, values[j], work);
                for (std::size_t i = 0; i <= j; ++i) {
                    work.charge();
                    const auto term = product(weighted, values[i], work);
                    sums[pos].lo += term.lo;
                    sums[pos].hi += term.hi;
                    ++pos;
                }
            }
        }
    }
    if (index != q.volumes.size())
        throw Code::InvalidInput;
    numeric::Array<PgBound> out;
    out.reserve(packed);
    for (const auto& x : sums) {
        work.charge();
        out.push_back(narrow(x, 3 * k, t));
    }
    return out;
}
} // namespace
numeric::Result<PgVolumeGram> PgVolumeGram::integrate(PgRank&& rank, const PgFrame& f,
                                                      const PgPartition& p, const PgQuadrature& q,
                                                      PgGramLimits limits,
                                                      const std::stop_token& stop) noexcept try {
    Budget work{limits, stop};
    auto result = compute(rank, f, p, q, work);
    return PgVolumeGram(std::move(rank), std::move(result), limits.output_bits);
} catch (Code c) {
    return std::unexpected(Failure(c, "pg.gram"));
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.gram.bytes"));
} catch (const std::overflow_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.gram.width"));
} catch (const std::range_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.gram.range"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.gram"));
}
numeric::Result<PgTransform> PgVolumeGram::condition(unsigned factor_bits, unsigned t_bits,
                                                     PgTransformLimits limits,
                                                     const std::stop_token& stop) && noexcept {
    auto result =
        PgTransform::generate(std::move(rank_), data_, bits_, factor_bits, t_bits, limits, stop);
    if (result)
        numeric::Array<PgBound>().swap(data_);
    return result;
}
} // namespace uvlas::structure
