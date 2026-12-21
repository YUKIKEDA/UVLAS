#include "structure/pg_quadrature.hpp"
#include "structure/pg_volume_gram.hpp"

#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
using Dec = boost::multiprecision::cpp_dec_float_100;
using Rule = std::vector<PgRuleNode>;
constexpr PgGramLimits budget{176, 150, {2'000'000'000, 8192}, {400'000'000, 100'000'000'000}};
const PgFrame frame{{{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}}}, {9, 7, 1}, 1};
PgRank make_rank(bool curved) {
    PgGraph graph{1, 0, 1, 0, {}};
    if (curved)
        graph.height[{2, 0}] = Q(1, 4);
    const auto d = PgDictionary::make(graph, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    const std::array<PgPoint, 3> patch{{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}};
    auto rank = PgRank::make(*d, patch, {4, 100, 1'000'000'000, 128, 4});
    REQUIRE(rank);
    return std::move(*rank);
}
PgPartition partition(const PgRank& r, unsigned id = 9) {
    const PgMesh mesh{
        r.data().domain, {Q(1, 8), Q(1, 8), Q(1, 8)}, {{0, 1, 2}}, {{id, -1, 1}}, {}, {}};
    auto p = PgPartition::make(r, mesh, {100, 1000, 1000, 10000, 1000000, 4096, 0});
    REQUIRE(p);
    return std::move(*p);
}
PgQuadrature rule(const PgPartition& p, unsigned n, unsigned layers) {
    const auto mid = [](unsigned count) {
        Rule out;
        for (unsigned j = 0; j < count; ++j)
            out.push_back({Q(2 * j + 1, 2 * count), Q(1, count)});
        return out;
    };
    const auto a = mid(n), z = mid(layers);
    auto q = PgQuadrature::make(p, a, a, z, {1'000'000, 1'000'000'000, 100'000'000, 4096});
    REQUIRE(q);
    return std::move(*q);
}
void check(const PgVolumeGram& g, unsigned left, unsigned right, const Dec& expected) {
    Dec lo = 0, hi = 0;
    const auto& w = g.basis().coordinates;
    for (const auto& x : w[left])
        for (const auto& y : w[right]) {
            const auto i = std::min(x.column, y.column), j = std::max(x.column, y.column);
            const auto& a = g.bounds()[j * (j + 1) / 2 + i];
            const Dec c = Q(x.weight * y.weight).convert_to<Dec>() / pow(Dec(2), g.bits());
            lo += c * (c < 0 ? a.hi : a.lo).convert_to<Dec>();
            hi += c * (c < 0 ? a.lo : a.hi).convert_to<Dec>();
        }
    REQUIRE(lo <= expected + Dec("1e-85"));
    REQUIRE(hi >= expected - Dec("1e-85"));
    REQUIRE(hi - lo < Dec("1e-40"));
}
TEST_CASE("Cut cylindrical graph encloses independent normal offset moments",
          "[pg][SH-D03][SH-D07][N4-02]") {
    auto r = make_rank(true);
    const auto p = partition(r);
    const auto q = rule(p, 2, 2);
    auto g = PgVolumeGram::integrate(std::move(r), frame, p, q, budget);
    REQUIRE(g);
    // x=s, z=s^2/4. Parallel surface area ratio is sqrt(g) - z_offset/(2g).
    Dec mass = 0, xmoment = 0, normal_x = 0, director_z = 0;
    for (const auto& node : q.data().volumes) {
        const auto& tri = p.data().volumes[node.volume];
        const auto& a = node.location;
        const Q x =
            tri.vertices[0].s * (1 - a.u - a.v) + tri.vertices[1].s * a.u + tri.vertices[2].s * a.v;
        const Dec s = x.convert_to<Dec>(), metric = 1 + s * s / 4;
        const Dec offset = (2 * a.depth.convert_to<Dec>() - 1) / 16;
        const Dec weight =
            node.mapped_weight.convert_to<Dec>() * (sqrt(metric) - offset / (2 * metric)) / 16;
        mass += weight;
        xmoment += s * weight;
        normal_x -= offset * s * weight / (2 * sqrt(metric));
        director_z += offset * weight / sqrt(metric);
    }
    check(*g, 30, 30, mass);
    check(*g, 0, 30, xmoment);
    check(*g, 27, 30, normal_x);
    check(*g, 29, 30, director_z);
    const auto failure = std::move(*g).condition(192, 160, budget.accumulation);
    REQUIRE_FALSE(failure);
    REQUIRE_FALSE(g->bounds().empty());
}
TEST_CASE("Discrete Gram retains full rank on a sufficiently sampled cut plate",
          "[pg][SH-D03][SH-D07]") {
    auto r = make_rank(false);
    const auto p = partition(r);
    const auto q = rule(p, 11, 3);
    auto gram = PgVolumeGram::integrate(std::move(r), frame, p, q, budget);
    REQUIRE(gram);
    check(*gram, 30, 30, Dec(1) / 64);
    auto t = std::move(*gram).condition(224, 160, budget.accumulation);
    REQUIRE(t);
    const auto w = t->required(30);
    REQUIRE(w);
    Q norm = 0;
    for (const auto& x : *w)
        norm += x.weight * x.weight;
    REQUIRE(abs(norm - Q(1, 64)) < Q(1, boost::multiprecision::cpp_int(1) << 70));
}
TEST_CASE("Volume Gram rejects stale rules, cancelled and underfunded work", "[pg][N4-08]") {
    const auto r = make_rank(false);
    const auto p = partition(r), other = partition(r, 42);
    const auto q = rule(p, 1, 1);
    const auto reject = [&](const PgPartition& selected, PgGramLimits lim, Code code,
                            const std::stop_token& stop = {}) {
        auto original = make_rank(false);
        const auto bad =
            PgVolumeGram::integrate(std::move(original), frame, selected, q, lim, stop);
        REQUIRE_FALSE(bad);
        REQUIRE(bad.error().code == code);
    };
    reject(other, budget, Code::InvalidInput);
    auto small = budget;
    small.accumulation.bytes = 1;
    reject(p, small, Code::ResourceExceeded);
    small = budget;
    small.reference.visits = 10;
    reject(p, small, Code::ResourceExceeded);
    small = budget;
    small.working_bits = 0;
    reject(p, small, Code::PrecisionUnresolved);
    small = budget;
    small.accumulation.actions = 0;
    reject(p, small, Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(p, budget, Code::Cancelled, stop.get_token());
}
TEST_CASE("Curved cut PG reproduces the undeformed coordinates after physical conditioning",
          "[pg][SH-D02][SH-D03][SH-D07]") {
    auto r = make_rank(true);
    const auto p = partition(r);
    const auto q = rule(p, 15, 3);
    // At this cut and curvature the coarse enclosure cannot certify the
    // same tolerance. A rejected transform must not consume the bound.
    auto coarse = PgVolumeGram::integrate(make_rank(true), frame, p, q, budget);
    REQUIRE(coarse);
    const auto rejected = std::move(*coarse).condition(224, 160, budget.accumulation);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::PrecisionUnresolved);
    REQUIRE_FALSE(coarse->bounds().empty());
    auto high = budget;
    high.working_bits = 384;
    high.output_bits = 352;
    auto gram = PgVolumeGram::integrate(std::move(r), frame, p, q, high);
    REQUIRE(gram);
    auto transform = std::move(*gram).condition(384, 320, budget.accumulation);
    if (!transform)
        FAIL(transform.error().operation.data());
    REQUIRE(transform);
    const std::array probes{PgSample{p.data().volumes.front(), {Q(1, 5), Q(1, 3), Q(4, 5)}}};
    const auto sample =
        pg_samples(*transform, frame, probes, budget.reference, budget.accumulation.bytes);
    REQUIRE(sample);
    const auto& point = sample->geometry.front();
    const auto& tri = probes[0].triangle;
    const auto& vertices = tri.vertices;
    const Q s = (7 * vertices[0].s + 3 * vertices[1].s + 5 * vertices[2].s) / 15;
    const Q y = (7 * vertices[0].t + 3 * vertices[1].t + 5 * vertices[2].t) / 15;
    const Q metric = 1 + s * s / 4;
    REQUIRE(point.g == metric);
    // X = (9-t,7+s,1+s^2/4)+3/80*(0,-s/2,1)/sqrt(1+s^2/4).
    const PgVector expected{
        {{9 - y, 0}, {7 + s, -3 * s / (160 * metric)}, {1 + s * s / 4, 3 / (80 * metric)}}};
    for (unsigned axis = 0; axis < 3; ++axis) {
        PgRadical position{};
        PgVector gradient{};
        auto apply = [&](unsigned field, const Q& scale) {
            const auto coords = transform->required(field);
            REQUIRE(coords);
            for (const auto& a : *coords) {
                const Q c = a.weight * scale;
                const auto& shape = sample->shapes[a.column];
                position.a += c * shape.value.a;
                position.b += c * shape.value.b;
                for (unsigned j = 0; j < 3; ++j) {
                    gradient[j].a += c * shape.gradient[j].a;
                    gradient[j].b += c * shape.gradient[j].b;
                }
            }
        };
        apply(30 + axis, frame.origin[axis]);
        for (unsigned k = 0; k < 3; ++k)
            if (frame.rotation[axis][k] != 0) {
                apply(k, frame.rotation[axis][k]);
                apply(27 + k, frame.rotation[axis][k]);
            }
        REQUIRE(position.a == expected[axis].a);
        REQUIRE(position.b == expected[axis].b);
        for (unsigned j = 0; j < 3; ++j) {
            REQUIRE(gradient[j].a == Q(axis == j ? 1 : 0));
            REQUIRE(gradient[j].b == 0);
        }
    }
}
} // namespace
