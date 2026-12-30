#include "structure/pg_plate.hpp"

#include "numeric/owned_array.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::structure {
namespace {
namespace mp = boost::multiprecision;
using numeric::Code;
using numeric::Failure;
using Z = mp::number<mp::cpp_int_backend<8192, 8192, mp::signed_magnitude, mp::checked, void>,
                     mp::et_off>;
struct Term {
    unsigned cell, u, v, z;
    Z value;
};
struct Meter {
    std::uint64_t left;
    const std::stop_token& stop;
    void tick(std::uint64_t k = 1) {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "pg.plate.cancel");
        if (k > left)
            throw Failure(Code::ResourceExceeded, "pg.plate.work");
        left -= k;
    }
    void cost(const Z& a, const Z& b) {
        tick(static_cast<std::uint64_t>(a.backend().size()) * b.backend().size());
    }
    Z times(const Z& a, const Z& b) {
        cost(a, b);
        return a * b;
    }
    Z divide(const Z& a, const Z& b) {
        cost(a, b);
        return a / b;
    }
    void include(Z& lcm, const Z& b) {
        Z x = lcm, y = b;
        while (y != 0) {
            cost(x, y);
            Z r = x % y;
            x = y;
            y = r;
        }
        lcm = times(divide(lcm, x), b);
    }
};
PgBound enclose(const Z& sum, const Z& denominator, unsigned bits, Meter& work) {
    const Z scaled = abs(sum) << bits;
    Z lo = work.divide(scaled, denominator);
    const Z hi = lo + (work.times(lo, denominator) == scaled ? 0 : 1);
    return sum < 0 ? PgBound{PgUnit(-hi), PgUnit(-lo)} : PgBound{PgUnit(lo), PgUnit(hi)};
}
void check_input(const PgRankData& r, const PgPlateScale& scale, Meter& work) {
    const auto n = r.graph.n;
    if (scale.length <= 0 || scale.thickness <= 0 || r.graph.width <= 0 || r.basis.empty() ||
        r.basis.size() > 933 || (n != 1 && n != 2 && n != 4) || r.area.size() != 4 * n * n)
        throw Failure(Code::InvalidInput, "pg.plate.shape");
    for (const auto& [power, value] : r.graph.height) {
        work.tick();
        if ((power.first || power.second) && value != 0)
            throw Failure(Code::Unsupported, "pg.plate.curved");
    }
    for (const auto& area : r.area) {
        work.tick();
        if (area != Rational(1, 4 * n * n))
            throw Failure(Code::Unsupported, "pg.plate.cut");
    }
}
numeric::Array<PgBound> integrate_plate(const PgRankData& r, const PgPlateScale& scale,
                                        unsigned bits, PgTransformLimits limits,
                                        const std::stop_token& stop) {
    Meter work{limits.actions, stop};
    work.tick();
    if (bits > 1535)
        throw Failure(Code::ResourceExceeded, "pg.plate.grid");
    check_input(r, scale, work);
    const auto rank = r.basis.size(), packed = rank * (rank + 1) / 2;
    std::size_t count = 0;
    for (const auto& col : r.basis) {
        work.tick();
        if (col.size() > 23296)
            throw Failure(Code::ResourceExceeded, "pg.plate.terms");
        count += col.size();
    }
    if (sizeof(PgPlate) + count * sizeof(Term) + (rank + 1) * sizeof(std::size_t) +
            packed * sizeof(PgBound) >
        limits.bytes)
        throw Failure(Code::ResourceExceeded, "pg.plate.bytes");
    const unsigned step = 4 * r.graph.n;
    // The basis coefficients are lifted to a common integer grid.  All
    // powers through 42 share the same moment denominator on each axis.
    Z den = 1, mu = 1;
    for (unsigned k = 1; k <= 43; k += 2)
        work.include(mu, Z(k));
    for (const auto& col : r.basis)
        for (const auto& a : col) {
            work.tick();
            work.include(den, Z(denominator(a.weight)));
        }
    const Z hn = work.times(Z(numerator(scale.thickness)), Z(denominator(scale.length)));
    const Z hd =
        work.times(2, work.times(Z(denominator(scale.thickness)), Z(numerator(scale.length))));
    const std::array<Z, 3> fields{work.times(2, work.times(hd, hd)),
                                  work.times(2, work.times(hn, hd)), work.times(hn, hn)};
    const Z divisor = work.times(den, fields[0]);
    const Z measure = work.times(hn, Z(numerator(r.graph.width)));
    const Z volume_den = work.times(Z(step * step), work.times(hd, Z(denominator(r.graph.width))));
    const Z common = work.times(
        volume_den, work.times(work.times(divisor, divisor), work.times(mu, work.times(mu, mu))));
    std::array<Z, 43> moment{};
    for (unsigned k = 0; k <= 42; k += 2)
        moment[k] = work.divide(2 * mu, k + 1);
    numeric::Array<Term> terms;
    terms.reserve(count);
    numeric::Array<std::size_t> start(rank + 1);
    for (std::size_t i = 0; i < rank; ++i) {
        start[i] = terms.size();
        for (const auto& a : r.basis[i]) {
            work.tick();
            const auto& row = r.rows.at(a.column);
            const auto z = static_cast<unsigned>(row.field);
            if (row.power.first > 21 || row.power.second > 21 || z > 2)
                throw Failure(Code::InvalidInput, "pg.plate.degree");
            const Z value =
                work.times(Z(numerator(a.weight)), work.divide(den, Z(denominator(a.weight))));
            terms.push_back({row.s * (2 * r.graph.n) + row.t, row.power.first, row.power.second, z,
                             work.times(value, fields[z])});
        }
        std::sort(terms.begin() + static_cast<std::ptrdiff_t>(start[i]), terms.end(),
                  [&](const Term& a, const Term& b) {
                      work.tick();
                      return std::tie(a.cell, a.z, a.u, a.v) < std::tie(b.cell, b.z, b.u, b.v);
                  });
    }
    start.back() = terms.size();
    numeric::Array<PgBound> result(packed);
    std::size_t p = 0;
    for (std::size_t j = 0; j < rank; ++j)
        for (std::size_t i = 0; i <= j; ++i) {
            Z sum = 0;
            auto first = start[j];
            for (auto a = start[i]; a < start[i + 1]; ++a) {
                work.tick();
                const auto& x = terms[a];
                while (first < start[j + 1] && terms[first].cell < x.cell) {
                    work.tick();
                    ++first;
                }
                for (auto b = first; b < start[j + 1] && terms[b].cell == x.cell; ++b) {
                    work.tick();
                    const auto& y = terms[b];
                    if (((x.u + y.u) | (x.v + y.v) | (x.z + y.z)) & 1U)
                        continue;
                    const Z uv = work.times(moment[x.u + y.u], moment[x.v + y.v]);
                    sum +=
                        work.times(work.times(x.value, y.value), work.times(uv, moment[x.z + y.z]));
                }
            }
            result[p++] = enclose(work.times(sum, measure), common, bits, work);
        }
    return result;
}
} // namespace
numeric::Result<PgPlate> PgPlate::integrate(PgRank&& rank, const PgPlateScale& scale, unsigned bits,
                                            PgTransformLimits limits,
                                            const std::stop_token& stop) noexcept {
    try {
        auto data = integrate_plate(rank.data(), scale, bits, limits, stop);
        return PgPlate(std::move(rank), std::move(data), bits);
    } catch (const Failure& f) {
        return std::unexpected(f);
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.plate.storage"));
    } catch (const std::overflow_error&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.plate.bits"));
    } catch (const std::range_error&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.plate.range"));
    } catch (...) {
        return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.plate.arithmetic"));
    }
}
numeric::Result<PgTransform> PgPlate::condition(unsigned factor_bits, unsigned transform_bits,
                                                PgTransformLimits limits,
                                                const std::stop_token& stop) && noexcept {
    auto result = PgTransform::generate(std::move(rank_), gram_, bits_, factor_bits, transform_bits,
                                        limits, stop);
    if (result)
        numeric::Array<PgBound>().swap(gram_);
    return result;
}
} // namespace uvlas::structure
