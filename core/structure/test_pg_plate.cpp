#include "structure/pg_plate.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <utility>
namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
using Z = boost::multiprecision::cpp_int;
constexpr PgTransformLimits limits{1'000'000'000, 200'000'000'000};
PgRank select(unsigned n, bool curved = false, bool cut = false) {
    PgGraph g{n, -Q(1, 3), Q(4, 5), Q(3, 20), {{{0, 0}, Q(1, 7)}}};
    if (curved)
        g.height[{1, 1}] = 1;
    const auto dict = PgDictionary::make(g, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(dict);
    const Q right = cut ? Q(3, 4) : Q(1);
    const std::array<PgPoint, 4> domain{{{0, 0}, {right, 0}, {right, 1}, {0, 1}}};
    auto rank = PgRank::make(*dict, domain, {4, 1000, 2'000'000'000, 128, 4});
    REQUIRE(rank);
    return std::move(*rank);
}
// Integrate directly with independent rational primitives per pair.
Q primitive(unsigned k) {
    return k % 2 == 1 ? Q(0) : Q(2, k + 1);
}
Q product(const PgRankData& r, std::size_t i, std::size_t j, const Q& h) {
    Q sum = 0;
    const std::array<Q, 3> scale{1, h, h * h / 2};
    for (const auto& x : r.basis[i])
        for (const auto& y : r.basis[j]) {
            const auto& a = r.rows[x.column];
            const auto& b = r.rows[y.column];
            if (a.s != b.s || a.t != b.t)
                continue;
            const auto k = static_cast<unsigned>(a.field), l = static_cast<unsigned>(b.field);
            sum += x.weight * y.weight * scale[k] * scale[l] * primitive(k + l) *
                   primitive(a.power.first + b.power.first) *
                   primitive(a.power.second + b.power.second);
        }
    return sum * r.graph.width * h / (16 * r.graph.n * r.graph.n);
}
Q inner(const PgMap& a, const PgMap& b) {
    Q value = 0;
    for (const auto& x : a)
        for (const auto& y : b)
            if (x.column == y.column)
                value += x.weight * y.weight;
    return value;
}
TEST_CASE("Physical PG Gram encloses exact moments and recovers Cartesian inertia",
          "[pg][SH-D03][SH-D07][N4-02]") {
    for (const unsigned n : {1U, 2U, 4U}) {
        CAPTURE(n);
        const PgPlateScale scale{3, Q(3, 50)};
        auto plate = PgPlate::integrate(select(n), scale, 224, limits);
        REQUIRE(plate);
        const auto& r = plate->basis();
        const std::size_t count = r.basis.size();
        const auto bounds = plate->bounds();
        REQUIRE(bounds.size() == count * (count + 1) / 2);
        const Z unit = Z(1) << plate->bits();
        for (std::size_t j = 0; j < count; ++j) {
            for (std::size_t i = 0; i <= j; ++i) {
                const auto& a = bounds[j * (j + 1) / 2 + i];
                REQUIRE((a.hi == a.lo || a.hi == a.lo + 1));
                if ((n == 1 && j % 7 == 0 && i % 5 == 0) || (j % 19 == 0 && i == j) ||
                    (j + 1 == count && i == j)) {
                    const auto actual = product(r, i, j, Q(1, 100)) * Q(unit);
                    REQUIRE(Q(Z(a.lo)) <= actual);
                    REQUIRE(Q(Z(a.hi)) >= actual);
                }
            }
        }
        auto t = std::move(*plate).condition(256, 200, limits);
        REQUIRE(t);
        for (unsigned k = 0; k < 33; ++k)
            REQUIRE(t->required(k));
        const auto one = t->required(30), x = t->required(0), y = t->required(1),
                   z = t->required(2), d = t->required(29);
        REQUIRE(one);
        REQUIRE(x);
        REQUIRE(y);
        REQUIRE(z);
        REQUIRE(d);
        const Q volume(2, 125), mx = -Q(1, 3) + Q(4, 5) / 2 + Q(3, 20) / 2;
        const Q epsilon(1, Z(1) << 67);
        REQUIRE(abs(inner(*one, *one) - volume) < epsilon);
        REQUIRE(abs(inner(*x, *one) - volume * mx) < epsilon);
        REQUIRE(abs(inner(*y, *one) - volume / 2) < epsilon);
        REQUIRE(abs(inner(*x, *x) - volume * (mx * mx + (Q(16, 25) + Q(9, 400)) / 12)) < epsilon);
        REQUIRE(abs(inner(*x, *y) - volume * (mx / 2 + Q(3, 20) / 12)) < epsilon);
        REQUIRE(abs(inner(*z, *one) - volume / 7) < epsilon);
        REQUIRE(abs(inner(*d, *d) - volume / 30000) < epsilon);
    }
}
TEST_CASE("Plate integration excludes cuts and curved graphs and preserves failed input",
          "[pg][SH-D07][N4-08]") {
    const PgPlateScale scale{1, Q(1, 8)};
    const auto reject = [&](PgRank&& r, Code code, PgPlateScale s, unsigned grid,
                            PgTransformLimits lim, const std::stop_token& stop = {}) {
        const auto size = r.data().basis.size();
        auto eval = [&]() { return PgPlate::integrate(std::move(r), s, grid, lim, stop); };
        const auto result = eval();
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
        REQUIRE(r.data().basis.size() == size);
    };
    reject(select(1, true), Code::Unsupported, scale, 96, limits);
    reject(select(1, false, true), Code::Unsupported, scale, 96, limits);
    reject(select(1), Code::InvalidInput, {1, 0}, 96, limits);
    reject(select(1), Code::ResourceExceeded, scale, 1536, limits);
    reject(select(1), Code::ResourceExceeded, scale, 96, {0, limits.actions});
    reject(select(1), Code::ResourceExceeded, scale, 96, {limits.bytes, 200});
    std::stop_source stop;
    stop.request_stop();
    reject(select(1), Code::Cancelled, scale, 96, limits, stop.get_token());
}
} // namespace
