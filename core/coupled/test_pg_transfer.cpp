#include "coupled/pg_transfer.hpp"
#include "structure/pg_plate.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <limits>
#include <utility>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using Q = Rational;
using S = uvlas::structure::shell::Scalar;
using uvlas::numeric::Code;
using Field = std::vector<Vec>;

namespace tr = uvlas::coupled::transfer;
constexpr tr::Key key{11, 2, 3, 4, 5};
constexpr Limits budget{100'000'000, 100'000};
struct Example {
    PgSamples points;
    Field x, dx, shift, v;
    std::array<tr::Site, 3> sites{{{tr::Kind::Vertex, 17, {1, 0}, {0, 1}},
                                   {tr::Kind::Collocation, 17, {2, 1}, {-1, 3}},
                                   {tr::Kind::Vertex, 25, {1, 0}, {0, 1}}}};
    std::array<tr::Load, 2> loads{{{17, {1, 2, 3}, {-1, 4, 7}}, {25, {5, 7, -1}, {2, 8, 0}}}};
    Example() {
        const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
        auto d =
            PgDictionary::make({1, 0, 1, 0, {}}, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
        REQUIRE(d);
        auto rank = PgRank::make(*d, square, {16, 1000, 1'000'000'000, 128, 4});
        REQUIRE(rank);
        constexpr PgTransformLimits plan{100'000'000, 1'000'000'000};
        auto plate = PgPlate::integrate(std::move(*rank), {1, Q(1, 8)}, 224, plan);
        REQUIRE(plate);
        auto t = std::move(*plate).condition(256, 192, plan);
        REQUIRE(t);
        PgVolumeTriangle tri{
            0, 0, {{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}}, {Q(1, 8), Q(1, 8), Q(1, 8)}, -1, 0, 3, 9};

        const std::array pts{PgSample{tri, {Q(1, 8), Q(1, 4), 1}},
                             PgSample{tri, {Q(3, 8), Q(3, 8), 1}},
                             PgSample{tri, {Q(1, 8), Q(1, 2), 1}}};
        const PgFrame frame{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, 1};
        auto samples = pg_samples(*t, frame, pts, {50'000'000, 8192}, 100'000'000);
        REQUIRE(samples);
        points = std::move(*samples);
        x.resize(points.columns);
        shift.resize(points.columns);
        for (unsigned mode : {0U, 1U, 2U, 27U, 28U, 29U, 30U}) {
            auto w = t->required(mode);
            REQUIRE(w);
            for (const auto& e : *w)
                (mode == 30 ? shift : x)[e.column][mode % 3] += e.weight.convert_to<S>();
        }

        v = x;
        dx = x;
        for (std::size_t i = 0; i < x.size(); ++i) {
            const auto [a, b, c] = x[i];
            x[i] = {a, b, c + a / 2};
            v[i] = {2 * b, -a, shift[i][0]};
            dx[i] = {0, 0, a + b};
        }
    }
    auto run(tr::Key state = key, Limits limits = budget, const std::stop_token& stop = {}) const {
        return tr::apply({key, points, sites}, {state, x, v, dx, v}, loads, limits, stop);
    }
};
void near(const S& a, const S& b) {
    REQUIRE(abs(a - b) < S("1e-48"));
}
void compare(const Vec& a, const Vec& b) {
    for (unsigned k = 0; k < 3; ++k)
        near(a[k], b[k]);
}
Vec moment(const Vec& r, const Vec& f) {
    return {r[1] * f[2] - r[2] * f[1], r[2] * f[0] - r[0] * f[2], r[0] * f[1] - r[1] * f[0]};
}
TEST_CASE("Nonmatching PG sites use material coordinates for the normal and its derivative",
          "[UW-D06][SH-D02]") {
    const Example e;
    auto r = e.run();
    REQUIRE(r);
    REQUIRE(r->key == key);
    const S u = S(1) / 16;
    const std::array<Vec, 3> xyz{{{u, 2 * u, u / 2}, {3 * u, 3 * u, 3 * u / 2}, {u, 4 * u, u / 2}}};
    for (unsigned p = 0; p < 3; ++p) {
        const auto& y = r->sites[p];
        const auto& x = xyz[p];
        compare(y.current.position, x);
        compare(y.current.velocity, {2 * x[1], -x[0], 1});
        compare(y.delta.position, {0, 0, x[0] + x[1]});
        compare(y.delta.velocity, y.current.velocity);
        compare(y.current.normal, {-1 / sqrt(S(5)), 0, 2 / sqrt(S(5))});
        compare(y.delta.normal, {-8 / (5 * sqrt(S(5))), -2 / sqrt(S(5)), -4 / (5 * sqrt(S(5)))});
    }
    compare(r->sites[1].current.chord, {2, 1, 1});
    compare(r->sites[1].current.span, {-1, 3, -S(1) / 2});
    compare(r->sites[1].delta.chord, {0, 0, 3});
    compare(r->sites[1].delta.span, {0, 0, 2});
    for (unsigned d = 0; d < 2; ++d) {
        const auto& q = d ? r->delta : r->generalized;
        Vec total{}, torque{}, exact{}, rot{};
        S work = 0, power = 0;
        for (std::size_t i = 0; i < q.size(); ++i) {
            const auto m = moment(e.x[i], q[i]);
            for (unsigned k = 0; k < 3; ++k) {
                work += e.v[i][k] * q[i][k];
                total[k] += e.shift[i][0] * q[i][k];
                torque[k] += m[k];
            }
        }
        for (unsigned j = 0; j < 2; ++j) {
            const auto& f = d ? e.loads[j].delta : e.loads[j].force;
            const auto& x = xyz[2 * j];
            const auto m = moment(x, f);
            power += 2 * x[1] * f[0] - x[0] * f[1] + f[2];
            for (unsigned k = 0; k < 3; ++k) {
                exact[k] += f[k];
                rot[k] += m[k];
            }
        }
        near(work, power);
        compare(total, exact);
        compare(torque, rot);
    }
}
TEST_CASE("PG load transfer rejects stale, ambiguous and degenerate maps atomically",
          "[UW-D06][SH-D03]") {
    Example e;
    auto code = [](const auto& r) {
        REQUIRE_FALSE(r);
        return r.error().code;
    };
    auto old = key;
    --old.generation;
    REQUIRE(code(e.run(old)) == Code::StaleGeneration);
    std::stop_source stop;
    stop.request_stop();
    REQUIRE(code(e.run(key, budget, stop.get_token())) == Code::Cancelled);
    REQUIRE(code(e.run(key, {1, 90})) == Code::ResourceExceeded);
    REQUIRE(code(e.run(key, {budget.bytes, 2})) == Code::ResourceExceeded);
    e.sites[2].id = 17;
    REQUIRE(code(e.run()) == Code::InvalidInput);
    e.sites[2].id = 25;
    std::swap(e.loads[0], e.loads[1]);
    REQUIRE(code(e.run()) == Code::InvalidInput);
    std::swap(e.loads[0], e.loads[1]);
    e.sites[1].span = {0, 0};
    REQUIRE(code(e.run()) == Code::GeometryInvalid);
    e.sites[1].span = {-1, 3};
    REQUIRE(e.run());
    e.v.back()[1] = std::numeric_limits<S>::quiet_NaN();
    REQUIRE(code(e.run()) == Code::Nonfinite);
}
} // namespace
