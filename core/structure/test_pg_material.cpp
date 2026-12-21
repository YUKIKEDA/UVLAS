#include "structure/pg_material.hpp"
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
const S vol = S(1) / 128;
constexpr Limits budget{100'000'000, 100'000};
struct Patch {
    PgSamples points;
    std::array<Q, 2> weights{Q(1, 8), Q(1, 8)};
    std::array<Layer, 2> layers{
        {{3, 2, Isotropic{12, 0}, Fibre{{1, 0, 0}}, {}},
         {7, 5, Orthotropic{{24, 18, 16}, {}, {3, 4, 5}}, Fibre{{1, 0, 0}}, {}}}};
    Field x, dx, shift;
    Patch() {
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
        const PgSample lower{tri, {Q(1, 3), Q(1, 3), Q(1, 2)}};
        tri.lower = 0;
        tri.upper = 1;
        tri.layer = 7;
        const std::array pts{lower, PgSample{tri, lower.location}};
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
        dx = x;
        for (auto& a : dx)
            a[1] = a[2] = 0;
    }
    auto run(Limits lim = budget, const std::stop_token& stop = {}) const {
        return evaluate(points, weights, layers, {x, dx}, lim, stop);
    }
};
Patch patch() {
    static const Patch initial;
    return initial;
}
void near(const S& a, const S& b) {
    REQUIRE(abs(a - b) < S("1e-32"));
}
S work(const Field& x, const Field& y) {
    S z = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
        for (unsigned j = 0; j < 3; ++j)
            z += x[i][j] * y[i][j];
    return z;
}
TEST_CASE("Layered PG affine fields recover stress, tangent and mass in physical volume",
          "[pg][SH-D04][MAT-D01]") {
    auto p = patch();
    auto r = p.run();
    REQUIRE(r);
    near(r->energy, 0);
    for (const auto& v : r->force)
        for (const auto& z : v)
            near(z, 0);
    const S l = S(5) / 4, e = (l * l - 1) / 2;
    p.layers[1].initial[0] = S(1) / 8;
    for (auto& a : p.x)
        a[0] *= l;
    r = p.run();
    REQUIRE(r);
    const S s = 12 * e, t = 24 * (e - S(1) / 8);
    near(r->stress[0].second_piola[0][0], s);
    near(r->stress[1].cauchy[0][0], l * t);
    near(r->energy, vol * (s * e + t * (e - S(1) / 8)) / 2);
    near(work(p.dx, r->force), vol * l * (s + t));
    near(work(p.dx, r->tangent), vol * (36 * l * l + s + t));
    near(work(p.shift, r->mass), vol * 7 / 6);
    p.dx = p.shift;
    r = p.run();
    REQUIRE(r);
    near(work(p.shift, r->mass), vol * 7);
    for (const auto& v : r->tangent)
        for (const auto& z : v)
            near(z, 0);
}
TEST_CASE("Mandel shear, orthotropic axes and coupled normal stress survive rotation",
          "[pg][MAT-D02][MAT-D03]") {
    auto p = patch();
    const S g = S(1) / 4;
    for (auto& a : p.x)
        a[0] += g * a[1];
    Effective m{{}, "controlled 3D"};
    for (unsigned i = 0; i < 6; ++i) {
        m.mandel[i].fill(1);
        m.mandel[i][i] += 10;
    }
    p.layers[0].law = m;
    p.layers[1].axes = Fibre{{0, 1, 0}};
    auto r = p.run();
    REQUIRE(r);
    const S sum = g * g / 2 + g / sqrt(S(2));
    near(r->stress[0].second_piola[2][2], sum);
    near(r->stress[0].second_piola[0][1], 5 * g + sum / sqrt(S(2)));
    near(r->stress[1].second_piola[1][1], 24 * g * g / 2);
    near(r->stress[1].second_piola[0][1], 5 * g);
    for (auto& a : p.x) {
        std::swap(a[0], a[1]);
        a[0] = -a[0];
    }
    auto spun = p.run();
    REQUIRE(spun);
    near(spun->energy, r->energy);
    for (std::size_t i = 0; i < p.x.size(); ++i) {
        near(spun->force[i][0], -r->force[i][1]);
        near(spun->force[i][1], r->force[i][0]);
    }
}
TEST_CASE(
    "PG prestress energy and complete force differentiate in arbitrary coefficient directions",
    "[pg][MAT-D08][SH-D04]") {
    auto p = patch();
    p.layers[0].law = Isotropic{21, S("0.3")};
    p.layers[1].initial = {0, 0, 0, S("0.04"), S("0.03"), S("0.01")};
    p.layers[1].axes = Tensor{{{0, 0, 1}, {1, 0, 0}, {0, 1, 0}}};
    std::get<Orthotropic>(p.layers[1].law).nu12_13_23 = {S("0.1"), S("0.2"), S("0.25")};
    for (std::size_t i = 0; i < p.x.size(); ++i) {
        p.x[i][2] += p.x[i][0] / 8;
        p.dx[i] = {S(i % 5) / 13, S(i % 7) / 17, S(i % 3) / 11};
    }
    const S h("1e-24");
    const auto mid = p.run();
    REQUIRE(mid);
    auto offset = [&](const S& step) {
        auto q = p;
        for (std::size_t i = 0; i < p.x.size(); ++i)
            for (unsigned j = 0; j < 3; ++j)
                q.x[i][j] += step * p.dx[i][j];
        return q.run();
    };
    // Central differences of the cubic force have exactly quadratic truncation.
    const S coarse("1e-20");
    auto error = [&](const S& step) {
        const auto high = offset(step), low = offset(-step);
        REQUIRE(high);
        REQUIRE(low);
        S worst = 0;
        for (std::size_t i = 0; i < p.x.size(); ++i)
            for (unsigned j = 0; j < 3; ++j)
                worst = std::max(worst, abs((high->force[i][j] - low->force[i][j]) / (2 * step) -
                                            mid->tangent[i][j]));
        return worst;
    };
    const auto ratio = error(coarse) / error(coarse / 2);
    REQUIRE(abs(ratio - 4) < S("1e-20"));
    auto plus = offset(h), minus = offset(-h);
    REQUIRE(plus);
    REQUIRE(minus);
    near((plus->energy - minus->energy) / (2 * h), work(p.dx, mid->force));
    for (std::size_t i = 0; i < p.x.size(); ++i)
        for (unsigned j = 0; j < 3; ++j)
            near((plus->force[i][j] - minus->force[i][j]) / (2 * h), mid->tangent[i][j]);
}
TEST_CASE("PG rejects nonphysical layers, invalid states and work overruns",
          "[pg][MAT-D04][SH-D04]") {
    auto p = patch();
    std::stop_source source;
    source.request_stop();
    auto code = [](const auto& r) {
        REQUIRE_FALSE(r);
        return r.error().code;
    };
    REQUIRE(code(p.run(budget, source.get_token())) == Code::Cancelled);
    REQUIRE(code(p.run({0, 100})) == Code::ResourceExceeded);
    REQUIRE(code(p.run({budget.bytes, 1})) == Code::ResourceExceeded);
    auto bad = [&](Layer a) {
        auto q = p;
        q.layers[0] = a;
        REQUIRE(code(q.run()) == Code::InvalidInput);
    };
    auto a = p.layers[0];
    auto repeated = p;
    repeated.layers[1].id = 3;
    REQUIRE(code(repeated.run()) == Code::InvalidInput);
    a.id = 7;
    bad(a);
    a = p.layers[0];
    a.density = 0;
    bad(a);
    a = p.layers[0];
    a.axes = Fibre{{0, 0, 1}};
    bad(a);
    a.axes = Tensor{{{1, 0, 0}, {0, -1, 0}, {0, 0, 1}}};
    bad(a);
    a = p.layers[0];
    a.initial[1] = -S(1) / 2;
    bad(a);
    a = p.layers[0];
    a.law = Isotropic{1, S("0.5")};
    bad(a);
    Effective m{{}, "test"};
    for (unsigned i = 0; i < 6; ++i)
        m.mandel[i][i] = 1;
    m.mandel[0][2] = 2;
    a.law = m;
    bad(a);
    m.mandel[2][0] = 2;
    a.law = m;
    bad(a);
    for (auto& v : p.x)
        v[2] = -v[2];
    REQUIRE(code(p.run()) == Code::GeometryInvalid);
    p.dx[0][2] = std::numeric_limits<S>::infinity();
    REQUIRE(code(p.run()) == Code::Nonfinite);
    REQUIRE(patch().run());
}
} // namespace
