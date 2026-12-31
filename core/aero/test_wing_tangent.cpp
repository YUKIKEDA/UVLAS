#include "aero/scatter_replay.hpp"
#include "aero/test_wing_support.hpp"
#include "aero/wing_tangent.hpp"

#include <boost/math/quadrature/gauss.hpp>

#include <bit>

namespace {
using namespace uvlas::aero::wing_test;
constexpr WingTangentLimits tolerances{
    limits, {{P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20}, 20, 1e-15};
Position affine(const Position& p) {
    const double x = p[0].hi, y = p[1].hi, z = p[2].hi;
    return xyz(.01 * x - .03 * y, .04 * y + .02 * z, .015 * x + .05 * y);
}
Position deflect(const Position& p) {
    auto v = affine(p);
    v[0].hi += .1;
    v[1].hi -= .25;
    v[2].hi += .3;
    return v;
}
Position motion(const Position& p) {
    return xyz(-.125, .05 * p[0].hi, .03 * p[1].hi + .1);
}
void add(Position& x, const Position& d, double t) {
    for (Ord a = 0; a < 3; ++a)
        x[a].lo += d[a].hi * t;
}
struct Experiment {
    Wing wing;
    std::vector<PointVariation> dx;
    std::vector<Station> ds;
    Experiment() {
        wing.mesh(1, 2, 5, 1.75);
        wing.mesh(1, 2, 0, 1.75, 10.);
        wing.prepare(true);
        for (const auto& p : wing.points)
            dx.push_back({p.id, deflect(p.current), motion(p.current)});
        for (const auto& s : wing.stations)
            ds.push_back({s.face, deflect(s.location), affine(s.chord_tangent),
                          affine(s.span_tangent), motion(s.location)});
    }
    WingInput input() const {
        return wing.input(3, .45);
    }
    WingDirection direction() const {
        return {wing.contact, wing.mapping,       dx,
                ds,           xyz(.15, -.1, .04), xyz(.12, .03, -.14),
                {.08, 0},     {-.125, 0},         EliminateCirculation{}};
    }
    WingSolution shifted(double t) const {
        const auto d = direction();
        auto in = input();
        auto points = wing.points;
        auto stations = wing.stations;
        auto rates = wing.rates;
        for (Ord i = 0; i < points.size(); ++i) {
            add(points[i].current, dx[i].location, t);
            add(rates[i], dx[i].velocity, t);
        }
        for (Ord i = 0; i < stations.size(); ++i) {
            add(stations[i].location, ds[i].location, t);
            add(stations[i].surface_velocity, ds[i].surface_velocity, t);
            add(stations[i].span_tangent, ds[i].span_tangent, t);
            add(stations[i].chord_tangent, ds[i].chord_tangent, t);
        }
        auto top = Topology::build({points, wing.edges, wing.faces, wing.te});
        REQUIRE(top);
        auto geometry = Contact::check(*top, {10000, 10000});
        REQUIRE(geometry);
        auto map = wing.mapping->motion();
        map.explicit_rate = rates;
        auto kinematics = Kinematics::check(*top, map);
        REQUIRE(kinematics);
        in.stations = stations;
        in.geometry = *geometry;
        in.mapping = *kinematics;
        add(in.wind, d.wind, t);
        add(in.origin, d.origin, t);
        in.radius.lo = t * d.radius.hi;
        in.density += t * d.density.hi;
        return solved(in);
    }
};
WingTangent tangent(const WingInput& in, const WingDirection& d,
                    WingTangentLimits settings = tolerances) {
    const auto answer = linearize_wing(in, d, settings);
    if (!answer)
        FAIL("tangent " << static_cast<int>(answer.error().code) << " "
                        << answer.error().operation.data());
    return *answer;
}
TEST_CASE("Two-wing implicit response agrees with independent closed-contour solves",
          "[AE-03][UI-D04][UW-D05][UW-D06][J1-D04]") {
    Experiment test;
    const auto d = test.direction();
    const auto x = test.input();
    auto t = tangent(x, d);
    REQUIRE(t.rows.size() == 4);
    REQUIRE(t.edges.size() == 10);
    REQUIRE(t.generalized.size() == 1);
    REQUIRE(t.vertices.size() == 12);
    CHECK(t.induction.contour_calls == 16 * (4 * 4 + 10));
    constexpr double h = 1. / 512;
    const auto a = test.shifted(-h), b = test.shifted(h), c = test.shifted(-h / 2),
               e = test.shifted(h / 2);
    auto check = [&](double value, auto field) {
        const double coarse = (field(b) - field(a)) / (2 * h);
        const double fine = (field(e) - field(c)) / h;
        const double reference = (4 * fine - coarse) / 3;
        CAPTURE(value, reference, coarse, fine);
        CHECK(std::abs(value - reference) < 1e-8 * std::max(1., std::abs(reference)));
    };
    for (Ord i = 0; i < t.rows.size(); ++i) {
        CAPTURE(i);
        check(t.rows[i].circulation.hi, [&](const auto& r) { return r.rows[i].circulation; });
        CHECK(std::abs(center(t.rows[i].residual)) < 1e-11);
    }
    for (Ord k = 0; k < 3; ++k) {
        CAPTURE(k);
        check(center(t.force[k]), [&](const auto& r) { return center(r.force[k]); });
        check(center(t.moment[k]), [&](const auto& r) { return center(r.moment[k]); });
        for (Ord i = 0; i < t.edges.size(); ++i) {
            CAPTURE(i);
            const auto& edge = t.edges[i];
            check(center(edge.force[k]),
                  [&](const auto& r) { return center(r.edges[i].force[k]); });
            check(center(edge.induced[k]),
                  [&](const auto& r) { return center(r.edges[i].induced[k]); });
            const auto& base = t.value.edges[i];
            const auto first = std::ranges::find(test.dx, base.first, &PointVariation::point);
            const auto last = std::ranges::find(test.dx, base.last, &PointVariation::point);
            REQUIRE(first != test.dx.end());
            REQUIRE(last != test.dx.end());
            CHECK(std::abs(center(edge.midpoint[k]) -
                           .5 * (first->location[k].hi + last->location[k].hi)) < 1e-14);
            CHECK(std::abs(center(edge.velocity[k]) -
                           .5 * (first->velocity[k].hi + last->velocity[k].hi)) < 1e-14);
        }
        for (Ord i = 0; i < t.vertices.size(); ++i)
            check(center(t.vertices[i].force[k]),
                  [&](const auto& r) { return center(r.vertices[i].force[k]); });
    }
    check(center(t.power), [](const auto& r) { return center(r.power); });
    check(center(t.generalized[0].force),
          [](const auto& r) { return center(r.generalized[0].force); });
}
} // namespace
namespace {
// Integrate one unit contour directly in physical coordinates. Each
// wing has two columns and no chordwise subdivision. Follow the six
// uncancelled sides of its bound and wake quads without reading D2 or T.
template <unsigned N>
double unit_column(const Wing& wing, Ord i, Ord j) {
    using Rule = boost::math::quadrature::gauss<double, N>;
    const auto& q = wing.stations[3 - i].location;
    const auto start = 9 * (j / 2) + j % 2;
    const std::array<Ord, 7> order{0, 1, 4, 7, 6, 3, 0};
    const auto angle = i < 2 ? 5 * rad : 0.;
    const double ny = (i % 2 ? -1. : 1.) * std::sin(angle), nz = std::cos(angle);
    double value = 0;
    for (Ord k = 0; k < 6; ++k) {
        const auto& a = wing.points[start + order[k]].current;
        const auto& b = wing.points[start + order[k + 1]].current;
        double e[3]{}, r[3]{};
        for (Ord u = 0; u < 3; ++u) {
            e[u] = b[u].hi - a[u].hi;
            r[u] = q[u].hi - a[u].hi;
        }
        const auto factor = ny * (e[2] * r[0] - e[0] * r[2]) + nz * (e[0] * r[1] - e[1] * r[0]);
        value += factor * Rule::integrate(
                              [&](double t) {
                                  double squared = .45 * .45;
                                  for (Ord u = 0; u < 3; ++u)
                                      squared += std::pow(r[u] - t * e[u], 2);
                                  return std::pow(squared, -1.5);
                              },
                              0., 1.);
    }
    return value / (4 * std::numbers::pi);
}
TEST_CASE("Prescribed circulation directions expose every uncondensed two-wing influence column",
          "[J1-D04][AE-03][UI-D04]") {
    Experiment test;
    const auto x = test.input();
    auto d = test.direction();
    auto implicit = tangent(x, d);
    std::vector<CirculationVariation> g;
    for (const auto& r : implicit.rows)
        g.push_back({r.face, {}});
    d.circulation = std::span<const CirculationVariation>(g);
    const auto fixed = tangent(x, d);
    d.wind = d.origin = {};
    d.radius = d.density = {};
    for (auto& p : test.dx)
        p.location = p.velocity = {};
    for (auto& s : test.ds)
        s.location = s.surface_velocity = s.chord_tangent = s.span_tangent = {};
    std::array<double, 4> correction{};
    for (Ord j = 0; j < 4; ++j) {
        g[j].delta = {1., 0};
        const auto column = tangent(x, d);
        CHECK(column.induction.contour_calls == 16 * (4 + 10));
        for (Ord i = 0; i < 4; ++i) {
            CAPTURE(i, j);
            const auto expected = unit_column<128>(test.wing, i, j);
            const auto actual = center(column.rows[i].residual);
            CAPTURE(expected, actual);
            REQUIRE(std::abs(expected - unit_column<96>(test.wing, i, j)) < 1e-10);
            CHECK(std::abs(expected - actual) < 1e-10);
            correction[i] += expected * implicit.rows[j].circulation.hi;
        }
        g[j].delta = {};
    }
    for (Ord i = 0; i < 4; ++i)
        CHECK(std::abs(center(fixed.rows[i].residual) + correction[i]) < 1e-10);
}
TEST_CASE("Explicit wing columns charge station and load entries against the static allowance",
          "[J1-D04][AE-03][UI-D04]") {
    Experiment test;
    const auto x = test.input();
    auto d = test.direction();
    std::vector<CirculationVariation> g;
    for (const auto& s : x.stations)
        g.push_back({s.face, {}});
    d.circulation = std::span<const CirculationVariation>(g);
    g.front().delta = {1., 0};
    const auto reference = tangent(x, d);
    auto cfg = tolerances;
    const auto cost = reference.induction.reservation;
    cfg.induction.local.budget = P1Limits{cost, Admission::Estimate};
    const auto unit = FixedScatterTerms::entry_bytes();
    const auto calls = reference.induction.contour_calls;
    REQUIRE(calls == 224);
    auto check = [](const P1Enclosure& a, const P1Enclosure& b) {
        auto bits = [](double y) { return std::bit_cast<std::uint64_t>(y); };
        REQUIRE(bits(a.center.hi) == bits(b.center.hi));
        REQUIRE(bits(a.center.lo) == bits(b.center.lo));
        REQUIRE(bits(a.radius) == bits(b.radius));
        REQUIRE(a.exponent == b.exponent);
    };
    for (const auto bytes : {unit - 1, 64 * unit, 65 * unit - 1, cost.result_bytes}) {
        CAPTURE(bytes);
        FixedScatterTerms table;
        const StaticReplay save{table, bytes}, read{table, {}};
        g.front().delta = {};
        const auto first = linearize_wing(x, d, cfg, {}, &save);
        REQUIRE(first);
        REQUIRE(first->induction.contour_calls == calls);
        const auto kept = std::min<std::uint64_t>(calls, bytes / unit);
        REQUIRE(table.bytes() == kept * unit);
        g.front().delta = {1., 0};
        const auto result = linearize_wing(x, d, cfg, {}, &read);
        REQUIRE(result);
        REQUIRE(result->induction.contour_calls == calls - kept);
        REQUIRE(result->induction.reservation == cost);
        REQUIRE(result->vertices.size() == reference.vertices.size());
        REQUIRE(result->rows.size() == reference.rows.size());
        for (Ord i = 0; i < reference.rows.size(); ++i)
            check(result->rows[i].residual, reference.rows[i].residual);
        for (Ord i = 0; i < reference.vertices.size(); ++i)
            for (Ord k = 0; k < 3; ++k)
                check(result->vertices[i].force[k], reference.vertices[i].force[k]);
        auto small = cfg;
        --small.induction.local.budget->capacity.result_bytes;
        const auto denied = linearize_wing(x, d, small, {}, &read);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
    }
}
TEST_CASE("Common translation preserves all steady outputs and a failed tangent can be retried",
          "[AE-03][UI-D05][UW-D06][J1-D04][N4-08]") {
    Experiment test;
    auto d = test.direction();
    const auto x = test.input();
    d.wind = {};
    d.radius = d.density = {};
    for (auto& p : test.dx) {
        p.location = d.origin;
        p.velocity = {};
    }
    for (auto& s : test.ds) {
        s.location = d.origin;
        s.surface_velocity = s.chord_tangent = s.span_tangent = {};
    }
    auto cost = plan_wing_induction(x, d);
    REQUIRE(cost);
    auto settings = tolerances;
    settings.induction.local.budget = P1Limits{*cost, Admission::Estimate};
    auto budget = settings;
    --budget.induction.local.budget->capacity.steps;
    const auto denied = linearize_wing(x, d, budget);
    REQUIRE_FALSE(denied);
    CHECK(denied.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = linearize_wing(x, d, settings, stop.get_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == Code::Cancelled);
    auto bad = d;
    bad.points = d.points.subspan(1);
    const auto incomplete = linearize_wing(x, bad, settings);
    REQUIRE_FALSE(incomplete);
    CHECK(incomplete.error().code == Code::InvalidInput);
    bad = d;
    bad.geometry.reset();
    const auto stale = linearize_wing(x, bad, settings);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == Code::StaleGeneration);
    const auto t = tangent(x, d, settings);
    CHECK(t.induction.reservation == *cost);
    CHECK(t.induction.steps <= cost->steps);
    for (const auto& r : t.rows)
        CHECK(std::abs(r.circulation.hi) < 1e-18);
    for (const auto& e : t.edges)
        for (Ord k = 0; k < 3; ++k) {
            CHECK(std::abs(center(e.force[k])) < 1e-18);
            CHECK(std::abs(center(e.induced[k])) < 1e-18);
        }
    for (Ord k = 0; k < 3; ++k) {
        CHECK(std::abs(center(t.moment[k])) < 1e-18);
        CHECK(std::abs(center(t.force[k])) < 1e-18);
    }
}
} // namespace
