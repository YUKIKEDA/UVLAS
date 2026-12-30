#include "structure/pg_transform.hpp"

#include "numeric/owned_array.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::structure {
namespace {
namespace mp = boost::multiprecision;
using numeric::Code;
using numeric::Failure;
template <unsigned Size>
using Fixed = mp::number<mp::cpp_int_backend<Size, Size, mp::signed_magnitude, mp::checked, void>,
                         mp::et_off>;
using Factor = Fixed<3072>;
using Wide = Fixed<8192>;
struct Interval {
    Wide lo{}, hi{};
};
constexpr auto limit_code = Code::ResourceExceeded;
template <class F>
auto checked(const F& run) noexcept -> numeric::Result<decltype(run())> {
    try {
        return run();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit_code, "pg.transform.storage"));
    } catch (const std::overflow_error&) {
        return std::unexpected(Failure(limit_code, "pg.transform.bits"));
    } catch (const std::range_error&) {
        return std::unexpected(Failure(limit_code, "pg.transform.range"));
    } catch (...) {
        return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.transform.arithmetic"));
    }
}
std::size_t index(std::size_t i, std::size_t j) {
    if (i > j)
        std::swap(i, j);
    return j * (j + 1) / 2 + i;
}
struct Work {
    std::uint64_t left;
    const std::stop_token& stop;
    void charge(std::uint64_t count = 1) {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "pg.transform.stop");
        if (count > left)
            throw Failure(limit_code, "pg.transform.work");
        left -= count;
    }
    template <class A, class B>
    void product(const A& a, const B& b) {
        charge(static_cast<std::uint64_t>(a.backend().size()) * b.backend().size());
    }
};
// Nearest even, with a strictly positive denominator.
Factor quotient(Factor x, const Factor& d, Work& work) {
    const bool negative = x < 0;
    if (negative)
        x = -x;
    work.product(x, d);
    Factor q = x / d;
    work.product(q, d);
    const Factor rem = x - q * d;
    const Factor other = d - rem;
    if (rem > other || (rem == other && mp::bit_test(q, 0)))
        ++q;
    return negative ? -q : q;
}
Factor root(const Factor& x, Work& work) {
    if (x <= 0)
        throw Failure(Code::PrecisionUnresolved, "pg.transform.pivot");
    Factor q = Factor(1) << ((mp::msb(x) + 2) / 2);
    for (;;) {
        work.product(x, q);
        const Factor next = (q + x / q) / 2;
        if (next >= q)
            break;
        q = next;
    }
    // Integral x cannot equal (q+1/2)^2.
    work.product(q, q);
    if (x - q * q > q)
        ++q;
    return q;
}
Factor midpoint(const PgBound& a, unsigned bits, unsigned f, Work& work) {
    const Factor sum = Factor(a.lo) + Factor(a.hi);
    const unsigned target = 2 * f;
    if (target < bits + 1)
        return quotient(sum, Factor(1) << (bits + 1 - target), work);
    const unsigned shift = target - bits - 1;
    const Factor magnitude = abs(sum) << shift;
    return sum < 0 ? -magnitude : magnitude;
}
void generate_units(std::span<const PgBound> gram, unsigned bits, unsigned f, unsigned t,
                    std::span<PgUnit> output, std::size_t n, Work& work) {
    numeric::Array<Factor> r(gram.size()), column(n);
    for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i <= j; ++i) {
            work.charge();
            const auto pos = index(i, j);
            Factor v = midpoint(gram[pos], bits, f, work);
            for (std::size_t k = 0; k < i; ++k) {
                const auto& a = r[index(k, i)];
                const auto& b = r[index(k, j)];
                work.product(a, b);
                v -= a * b;
            }
            r[pos] = i == j ? root(v, work) : quotient(v, r[index(i, i)], work);
        }
        // Invert one upper column on the factor grid before changing grids.
        for (std::size_t i = j + 1; i-- > 0;) {
            work.charge();
            Factor v = i == j ? Factor(1) << (2 * f) : Factor(0);
            for (std::size_t k = i + 1; k <= j; ++k) {
                const auto& a = r[index(i, k)];
                work.product(a, column[k]);
                v -= a * column[k];
            }
            const auto& u = column[i] = quotient(v, r[index(i, i)], work);
            if (t < f)
                output[index(i, j)] = PgUnit(quotient(u, Factor(1) << (f - t), work));
            else {
                const Factor magnitude = abs(u) << (t - f);
                output[index(i, j)] = PgUnit(u < 0 ? -magnitude : magnitude);
            }
        }
    }
}
template <class Bound>
void add(Interval& dst, const Bound& src, const PgUnit& x, Work& work) {
    work.charge();
    if (x == 0)
        return;
    const auto& lo = x < 0 ? src.hi : src.lo;
    const auto& hi = x < 0 ? src.lo : src.hi;
    work.product(lo, x);
    work.product(hi, x);
    dst.lo += Wide(lo) * Wide(x);
    dst.hi += Wide(hi) * Wide(x);
}
void verify(std::span<const PgBound> gram, unsigned bits, std::span<const PgUnit> t, unsigned frac,
            std::size_t n, Work& work) {
    const Wide one = Wide(1) << (bits + 2 * frac);
    const Wide scale("100000000000000000000");
    numeric::Array<Interval> col(n);
    numeric::Array<Wide> sums(n);
    for (std::size_t j = 0; j < n; ++j) {
        if (t[index(j, j)] <= 0)
            throw Failure(Code::RankUnresolved, "pg.transform.diagonal");
        for (std::size_t i = 0; i < n; ++i) {
            col[i] = {};
            for (std::size_t k = 0; k <= j; ++k)
                add(col[i], gram[index(i, k)], t[index(k, j)], work);
        }
        for (std::size_t i = 0; i <= j; ++i) {
            Interval v;
            for (std::size_t k = 0; k <= i; ++k)
                add(v, col[k], t[index(k, i)], work);
            if (i == j) {
                v.lo -= one;
                v.hi -= one;
            }
            const Wide error = std::max(abs(v.lo), abs(v.hi));
            sums[i] += error;
            if (i != j)
                sums[j] += error;
            work.charge();
        }
    }
    for (const auto& sum : sums) {
        work.product(sum, scale);
        if (sum * scale > one)
            throw Failure(Code::PrecisionUnresolved, "pg.transform.congruence");
    }
}
numeric::Array<PgUnit> transform(const PgRankData& rank, std::span<const PgBound> gram,
                                 unsigned bits, std::optional<unsigned> factor,
                                 std::span<const PgUnit> candidate, unsigned t,
                                 PgTransformLimits limits, const std::stop_token& stop) {
    Work work{limits.actions, stop};
    work.charge();
    const auto n = rank.basis.size();
    if (n == 0 || n > 933 || gram.size() != n * (n + 1) / 2 ||
        (!factor && candidate.size() != gram.size()))
        throw Failure(Code::InvalidInput, "pg.transform.shape");
    if (bits > 1535 || factor.value_or(0) > 1535 || t > 1535)
        throw Failure(limit_code, "pg.transform.grid");
    const auto p = gram.size();
    const auto generate_bytes = (p + n) * sizeof(Factor);
    const auto verify_bytes = p * sizeof(PgBound) + n * (sizeof(Interval) + sizeof(Wide));
    const auto total =
        sizeof(PgTransform) + p * sizeof(PgUnit) + std::max(generate_bytes, verify_bytes);
    if (total > limits.bytes)
        throw Failure(limit_code, "pg.transform.bytes");
    for (const auto& a : gram) {
        work.charge();
        if (a.lo > a.hi)
            throw Failure(Code::InvalidInput, "pg.transform.interval");
    }
    numeric::Array<PgUnit> units(p);
    if (factor)
        generate_units(gram, bits, *factor, t, units, n, work);
    else
        for (std::size_t k = 0; k < p; ++k) {
            work.charge();
            units[k] = candidate[k];
        }
    verify(gram, bits, units, t, n, work);
    return units;
}
Rational exact(const PgUnit& x, unsigned bits) {
    return Rational(numeric::ExactInteger(x), numeric::ExactInteger(1) << bits);
}
} // namespace
numeric::Result<PgTransform> PgTransform::generate(PgRank&& rank, std::span<const PgBound> gram,
                                                   unsigned bits, unsigned factor, unsigned t,
                                                   PgTransformLimits limits,
                                                   const std::stop_token& stop) noexcept {
    return checked([&] {
        auto units = transform(rank.data(), gram, bits, factor, {}, t, limits, stop);
        return PgTransform(std::move(rank), std::move(units), t);
    });
}
numeric::Result<PgTransform> PgTransform::certify(PgRank&& rank, std::span<const PgBound> gram,
                                                  unsigned bits, std::span<const PgUnit> candidate,
                                                  unsigned t, PgTransformLimits limits,
                                                  const std::stop_token& stop) noexcept {
    return checked([&] {
        auto units = transform(rank.data(), gram, bits, std::nullopt, candidate, t, limits, stop);
        return PgTransform(std::move(rank), std::move(units), t);
    });
}
numeric::Result<PgMap> PgTransform::column(unsigned j) const noexcept {
    return checked([&] {
        const auto& b = basis().basis;
        if (j >= b.size())
            throw Failure(Code::InvalidInput, "pg.transform.column");
        std::map<unsigned, Rational> entries;
        for (unsigned i = 0; i <= j; ++i) {
            const auto& x = t_[index(i, j)];
            if (x != 0) {
                const auto coefficient = exact(x, bits_);
                for (const auto& a : b[i])
                    entries[a.column] += a.weight * coefficient;
            }
        }
        PgMap result;
        for (auto& [row, value] : entries)
            if (value != 0)
                result.push_back({row, std::move(value)});
        return result;
    });
}
numeric::Result<PgMap> PgTransform::required(unsigned k) const noexcept {
    return checked([&] {
        if (k >= 33 || basis().coordinates.size() <= k)
            throw Failure(Code::InvalidInput, "pg.transform.required");
        const auto n = basis().required_rank;
        numeric::Array<Rational> values(n);
        for (const auto& a : basis().coordinates[k])
            values.at(a.column) = a.weight;
        for (unsigned j = n; j-- > 0;) {
            values[j] /= exact(t_[index(j, j)], bits_);
            for (unsigned i = 0; i < j; ++i)
                values[i] -= values[j] * exact(t_[index(i, j)], bits_);
        }
        PgMap result;
        for (unsigned i = 0; i < n; ++i)
            if (values[i] != 0)
                result.push_back({i, std::move(values[i])});
        return result;
    });
}
} // namespace uvlas::structure
