#include "coupled/pg_wing.hpp"
#include "structure/pg_plate.hpp"
#include "structure/pg_quadrature.hpp"
#include "structure/pg_volume_gram.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using namespace uvlas::structure;
namespace tr = uvlas::coupled::transfer;
using uvlas::numeric::Code;
using Q = Rational;
constexpr tr::Key key{1, 2, 3, 4, 5};
const Q limit = Q(1) / (boost::multiprecision::cpp_int(1) << 85);
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
struct Fixture {
    PgSamples rows;
    std::vector<PgTriple> x, v;
    std::vector<Q> translation;
    std::vector<Point> points;
    std::vector<tr::Site> sites;
    std::vector<Face> faces;
    std::vector<Edge> edges;
    std::vector<DirectedEdge> te;
    explicit Fixture(bool curved = false) {
        const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
        PgGraph graph{1, 0, 1, 0, {}};
        if (curved)
            graph.height[{2, 0}] = Q(1, 4);
        auto d = PgDictionary::make(graph, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
        REQUIRE(d);
        const std::array<PgPoint, 3> cut{{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}};
        auto rank = PgRank::make(
            *d, curved ? std::span<const PgPoint>(cut) : std::span<const PgPoint>(square),
            {16, 1000, 1'000'000'000, 128, 4});
        REQUIRE(rank);
        const PgFrame identity{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, 1};
        auto transform = [&]() {
            if (curved) {
                const PgMesh mesh{rank->data().domain,
                                  {Q(1, 8), Q(1, 8), Q(1, 8)},
                                  {{0, 1, 2}},
                                  {{3, -1, 1}},
                                  {},
                                  {}};
                auto part =
                    PgPartition::make(*rank, mesh, {100, 1000, 1000, 10000, 1000000, 4096, 0});
                REQUIRE(part);
                auto mid = [](unsigned n) {
                    std::vector<PgRuleNode> rule;
                    for (unsigned j = 0; j < n; ++j)
                        rule.push_back({Q(2 * j + 1, 2 * n), Q(1, n)});
                    return rule;
                };
                const auto u = mid(15), z = mid(3);
                const auto quad = PgQuadrature::make(*part, u, u, z,
                                                     {1'000'000, 1'000'000'000, 100'000'000, 4096});
                REQUIRE(quad);
                constexpr PgGramLimits budget{
                    384, 352, {2'000'000'000, 8192}, {400'000'000, 100'000'000'000}};
                auto gram =
                    PgVolumeGram::integrate(std::move(*rank), identity, *part, *quad, budget);
                REQUIRE(gram);
                return std::move(*gram).condition(384, 320, budget.accumulation);
            }
            constexpr PgTransformLimits plan{100'000'000, 1'000'000'000};
            auto plate = PgPlate::integrate(std::move(*rank), {1, Q(1, 8)}, 224, plan);
            REQUIRE(plate);
            return std::move(*plate).condition(256, 192, plan);
        };
        auto t = transform();
        REQUIRE(t);
        const PgVolumeTriangle tri{
            0, 0, {{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}}, {Q(1, 8), Q(1, 8), Q(1, 8)}, -1, 1, 3, 9};
        std::vector<PgSample> samples;
        for (unsigned i = 0; i < 6; ++i) {
            const auto target = xyz(4.25, .125 * (i % 2), 0);
            points.push_back({{i}, {3}, 2, target, target});
            if (i < 4) {
                sites.push_back({tr::Kind::Vertex, i, {1, 0}, {0, 1}});
                samples.push_back({tri, {i < 2 ? Q(1, 8) : Q(1, 2), Q(i % 2, 4), Q(1, 2)}});
            }
        }
        sites.push_back({tr::Kind::Collocation, 11, {1, 0}, {0, 1}});
        samples.push_back({tri, {Q(3, 8), Q(1, 8), Q(1, 2)}});
        if (curved)
            for (auto& sample : samples)
                sample.location.depth = 1;
        auto prepared = pg_samples(*t, identity, samples, {50'000'000, 8192}, 200'000'000);
        REQUIRE(prepared);
        rows = std::move(*prepared);
        x.resize(rows.columns);
        v.resize(rows.columns);
        translation.resize(rows.columns);
        for (unsigned k : {0U, 1U, 2U, 27U, 28U, 29U, 30U}) {
            const auto w = t->required(k);
            REQUIRE(w);
            for (const auto& a : *w) {
                if (k == 30) {
                    translation[a.column] = a.weight;
                    v[a.column][2] = a.weight / 8;
                } else
                    x[a.column][k % 3] += a.weight;
            }
        }
        std::map<std::pair<unsigned, unsigned>, EdgeId> index;
        auto edge = [&](unsigned a, unsigned b) {
            auto pair = std::minmax(a, b);
            auto [it, inserted] = index.emplace(pair, EdgeId{100 + edges.size()});
            if (inserted)
                edges.push_back({it->second, {pair.first}, {pair.second}});
            return DirectedEdge{it->second, a < b ? 1 : -1};
        };
        for (unsigned i : {0U, 2U}) {
            Quad q{{FacetId{20 + i}, FacetId{21 + i}},
                   {PointId{i}, PointId{i + 1}, PointId{i + 3}, PointId{i + 2}},
                   {edge(i, i + 1), edge(i + 1, i + 3), edge(i + 3, i + 2), edge(i + 2, i)},
                   edge(i, i + 3)};
            faces.push_back({{11 + i}, i ? Role{Wake{{1}}} : Role{Bound{}}, q});
            if (i)
                te.push_back(q.boundary[0]);
        }
    }
    auto run(tr::Widths widths = {limit, limit, limit, limit},
             std::uint64_t actions = 100000) const {
        return tr::prepare({key, rows, sites}, {key, x, v, {1}}, {points, edges, faces, te}, widths,
                           {100000, 100000}, actions);
    }
};
double center(const P1Enclosure& a) {
    return std::ldexp(a.center.hi + a.center.lo, a.exponent);
}
void near(double a, double b) {
    REQUIRE(std::abs(a - b) < 1e-10);
}
TEST_CASE(
    "A single PG patch drives a nonmatching finite wing and recovers the independent plate wrench",
    "[UW-D06][N4-06]") {
    Fixture e;
    const auto input = e.run();
    if (!input)
        FAIL(input.error().operation.data());
    REQUIRE(input->error.coefficient > 0);
    REQUIRE(input->error.coefficient <= limit);
    const auto wind = xyz(8, 0, 1);
    const WingLimits limits{{128ULL << 20, 16ULL << 20, 2000, 10'000'000, 2'000'000, 40'000'000},
                            Admission::Estimate,
                            1e-9,
                            20.,
                            1e-6};
    const auto r = solve_wing({input->contact,
                               input->kinematics,
                               input->stations,
                               {},
                               wind,
                               xyz(0, .0625, 0),
                               {.01, 0},
                               1.25},
                              limits);
    if (!r)
        FAIL(r.error().operation.data());
    const SteadyLimits direct{
        4,
        {10000, 10000},
        {{P1Precision::TwoWord, 1e-26, 1e-26}, 1e-23, 1e-23, 1e-23, 1e-23, 1e-23},
        1e-13,
        10,
        1e-20};
    const auto ref = solve_plate(
        {1, 1, .25, .125, 4, 1.25, {.01, 0}, wind, xyz(0, 0, .125), {}, SteadyWakeClosure{}},
        direct);
    if (!ref)
        FAIL(ref.error().operation.data());
    near(r->rows.at(0).circulation, ref->circulation.at(0));
    REQUIRE(std::abs(center(r->force[2])) > 1e-4);
    std::array<double, 3> resultant{}, torque{};
    double work = 0;
    for (std::size_t i = 0; i < e.x.size(); ++i) {
        const double shift = e.translation[i].convert_to<double>();
        for (unsigned k = 0; k < 3; ++k) {
            auto component = [&](unsigned j) {
                return e.x[i][j].convert_to<double>() - (j == 1 ? .0625 * shift : 0.);
            };
            auto load = [&](unsigned j) { return center(r->generalized.at(3 * i + j).force); };
            work += e.v[i][k].convert_to<double>() * load(k);
            resultant[k] += shift * load(k);
            const unsigned a = (k + 1) % 3, b = (k + 2) % 3;
            torque[k] += component(a) * load(b) - component(b) * load(a);
        }
    }
    near(work, center(ref->translation_power));
    for (unsigned k = 0; k < 3; ++k) {
        near(resultant[k], center(ref->force[k]));
        near(torque[k], center(ref->moment[k]));
        near(center(r->force[k]), resultant[k]);
        near(center(r->moment[k]), torque[k]);
    }
}
TEST_CASE("PG wing admission checks exact residuals even below binary64 range", "[UW-D06][N4-06]") {
    Fixture e;
    auto code = [](const auto& r) {
        REQUIRE_FALSE(r);
        return r.error().code;
    };
    REQUIRE(code(e.run({}, 1)) == Code::ResourceExceeded);
    REQUIRE(code(e.run({})) == Code::PrecisionUnresolved);
    e.points[0].map_version = 4;
    REQUIRE(code(e.run()) == Code::StaleGeneration);
    e.points[0].map_version = 2;
    e.sites[0].id = 43;
    REQUIRE(code(e.run()) == Code::InvalidInput);
    e.sites[0].id = 0;
    e.v[0][0] = Q(1) / (boost::multiprecision::cpp_int(1) << 1200);
    REQUIRE(code(e.run({limit, 0, limit, limit})) == Code::PrecisionUnresolved);
    REQUIRE(e.run());
    e.rows.geometry.front().g = 0;
    REQUIRE(code(e.run()) == Code::GeometryInvalid);
}

TEST_CASE("Curved PG wing encloses exact offsets, slopes and rigid rates",
          "[UW-D06][SH-D03][N4-06]") {
    Fixture e(true);
    auto input = e.run();
    if (!input)
        FAIL(input.error().operation.data());
    using S = tr::Scalar;
    auto check = [](uvlas::numeric::WordPair word, const S& expected, const Q& error) {
        REQUIRE(abs(S(word.hi) + word.lo - expected) <= error.convert_to<S>() + S("1e-75"));
    };
    const auto& st = input->stations.at(0);
    const S u = S(3) / 16, h = S(1) / 16, g = 1 + u * u / 4, r = sqrt(g);
    check(st.location[0], u - h * u / (2 * r), input->error.metres);
    check(st.location[2], u * u / 4 + h / r, input->error.metres);
    check(st.chord_tangent[0], 1 - h / (2 * g * r), input->error.tangent);
    check(st.chord_tangent[2], u / 2 - h * u / (4 * g * r), input->error.tangent);
    check(st.span_tangent[1], 1, input->error.tangent);
    check(st.surface_velocity[2], S(1) / 8, input->error.speed);
    REQUIRE(input->error.metres > 0);
    REQUIRE(input->error.metres <= limit);
    REQUIRE(input->error.tangent <= limit);
    auto bad = e.run({0, limit, limit, limit});
    REQUIRE_FALSE(bad);
    REQUIRE(bad.error().code == Code::PrecisionUnresolved);
    // The undeformed F=I cancels all gradient radicals. Exercise a
    // non-affine column as well, so the product of two radicals matters.
    const auto& geo = e.rows.geometry.back();
    auto number = [&](const PgRadical& t) -> S {
        return t.a.convert_to<S>() + r * t.b.convert_to<S>();
    };
    const auto n = e.rows.columns;
    bool found = false;
    for (std::size_t i = 0; i < n; ++i) {
        const auto& row = e.rows.shapes[(e.rows.geometry.size() - 1) * n + i];
        S derivative = 0;
        Q irrational_product = 0;
        for (unsigned j = 0; j < 3; ++j) {
            derivative += number(row.gradient[j]) * number(geo.jacobian[j][0]);
            irrational_product += row.gradient[j].b * geo.jacobian[j][0].b;
        }
        if (irrational_product == 0)
            continue;
        found = true;
        e.x[i][2] += Q(1, 1024);
        auto perturbed = e.run();
        REQUIRE(perturbed);
        check(perturbed->stations.at(0).chord_tangent[2],
              u / 2 - h * u / (4 * g * r) + derivative / 1024, perturbed->error.tangent);
        break;
    }
    REQUIRE(found);
}
} // namespace
