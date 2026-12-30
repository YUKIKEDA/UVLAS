#include "structure/pg_partition.hpp"
#include "structure/pg_web.hpp"
#include "structure/pg_web_trim.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
constexpr PgReferenceLimits limits{10000, 32768};
const Q sweep(0x1.74b49cf3902d4p-2);
const PgFrame frame{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, Q(6, 5)};
PgRank rank_for(const PgGraph& graph, std::span<const PgPoint> domain) {
    const auto dict = PgDictionary::make(graph, {21, 933, 10000000, 1000000, 2000000000});
    REQUIRE(dict);
    auto rank = PgRank::make(*dict, domain,
                             {16, 1000, 100000000000ULL, 128, 4, PgRank::denominator_bytes()});
    REQUIRE(rank);
    return std::move(*rank);
}
PgSample locate(const PgPartition& partition, const PgPoint& p) {
    for (const auto& v : partition.data().volumes) {
        if (v.lower != -1)
            continue;
        const auto& [a, b, c] = v.vertices;
        const Q d = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
        const Q u = ((p.s - a.s) * (c.t - a.t) - (p.t - a.t) * (c.s - a.s)) / d;
        const Q w = ((p.t - a.t) * (b.s - a.s) - (p.s - a.s) * (b.t - a.t)) / d;
        if (u >= 0 && w >= 0 && u + w <= 1)
            return {v, {u, w, 0}};
    }
    FAIL("point outside the skin");
}
Q height(const PgPoint& p) {
    const Q y = Q(6, 5) * p.t, a = Q(2, 5) * p.s;
    return y / 25 + a * (Q(2, 5) - y / 6 - a) / 5;
}
PgPoint interpolate(const PgWebSegment& line, const Q& x) {
    return {(1 - x) * line.first.s + x * line.last.s, (1 - x) * line.first.t + x * line.last.t};
}
double real(const Q& x) {
    return x.convert_to<double>();
}
void compare(const PgWebPosition& f, const PgWebSegment& line, const PgPoint& p) {
    REQUIRE(f.underside.chart == p);
    const auto& z = f.z;
    REQUIRE(z[2] != 0);
    for (unsigned i = 0; i <= 4; ++i) {
        const Q u(i, 4);
        const auto v = interpolate(line, u);
        REQUIRE(f.origin[0] + u * f.tangent[0] == Q(2, 5) * v.s + Q(6, 5) * sweep * v.t);
        REQUIRE(f.origin[1] + u * f.tangent[1] == Q(6, 5) * v.t);
        REQUIRE(z[0] + u * (z[1] + u * z[2]) == height(v));
    }
    // Independent A5-04 graph in SI. Differentiate along world x,y,
    // then offset the skin by 0.5 mm along its negative unit normal.
    const double y = 1.2 * real(p.t), a = .4 * real(p.s), c = .4 - y / 6, k = real(sweep);
    const double gx = (c - 2 * a) / 5, gy = .04 - k * gx - a / 30;
    const double g = 1 + gx * gx + gy * gy, h = .0005 / std::sqrt(g);
    const double x = k * y + a + h * gx, yp = y + h * gy, zp = .04 * y + .2 * a * (c - a) - h;
    const auto value = [&](const PgRadical& r) { return real(r.a) + std::sqrt(g) * real(r.b); };
    REQUIRE(std::abs(real(f.underside.g) - g) < 1e-12);
    const double u = value(f.along), v = value(f.across);
    REQUIRE(std::abs(real(f.origin[0]) + u * real(f.tangent[0]) - v * real(f.tangent[1]) - x) <
            1e-12);
    REQUIRE(std::abs(real(f.origin[1]) + u * real(f.tangent[1]) + v * real(f.tangent[0]) - yp) <
            1e-12);
    REQUIRE(std::abs(real(z[0]) + u * (real(z[1]) + u * real(z[2])) - value(f.depth) - zp) < 1e-12);
    const double xx = -.4, xy = .4 * k - 1. / 30, yy = k / 15 - .4 * k * k;
    const double ax = (gx * xx + gy * xy) / g, ay = (gx * xy + gy * yy) / g;
    const double det = .48 * ((1 + h * (xx - gx * ax)) * (1 + h * (yy - gy * ay)) -
                              h * h * (xy - gx * ay) * (xy - gy * ax));
    REQUIRE(std::abs(value(f.projected_jacobian) - det) < 1e-12);
    REQUIRE(std::abs(value(f.squared_area) - det * det * g) < 1e-12);
}
// Invert the horizontal projection using the independently specified A5
// graph. The normal displacement is a contraction on these interior strips.
struct Pullback {
    PgPoint chart;
    double inverse_jacobian;
};
Pullback pullback(double xp, double yp) {
    const double k = real(sweep);
    double x = xp, y = yp, gx = 0, gy = 0, g = 0, h = 0;
    for (int j = 0; j < 10; ++j) {
        const double a = x - k * y;
        gx = (.4 - y / 6 - 2 * a) / 5;
        gy = .04 - k * gx - a / 30;
        g = 1 + gx * gx + gy * gy;
        h = .0005 / std::sqrt(g);
        x = xp - h * gx;
        y = yp - h * gy;
    }
    const double xx = -.4, xy = .4 * k - 1. / 30, yy = k / 15 - .4 * k * k;
    const double ax = (gx * xx + gy * xy) / g, ay = (gx * xy + gy * yy) / g;
    const double determinant = .48 * ((1 + h * (xx - gx * ax)) * (1 + h * (yy - gy * ay)) -
                                      h * h * (xy - gx * ay) * (xy - gy * ax));
    return {{Q((x - k * y) / .4), Q(y / 1.2)}, 1 / determinant};
}
void integrate_intersections(const PgRank& rank, const PgPartition& partition) {
    const Q width(1, 1250), depth(1, 40);
    const PgVerticalMember web{1, {{Q(13, 20), 0}, {Q(13, 40), 1}, width}};
    const double slope = real(sweep) - .65 / 6, w = real(width), d = real(depth);
    const double hw = w * std::hypot(1., slope) / 2;
    const double node = 1 / std::sqrt(3.);
    for (unsigned rib = 1; rib <= 3; ++rib) {
        CAPTURE(rib);
        const Q t(rib, 4), span = 1 - t / 2;
        const PgVerticalMember cross{rib + 1, {{span / 10, t}, {9 * span / 10, t}, width}};
        const double cy = .3 * rib, c = .4 - cy / 6, le = cy * real(sweep);
        std::array<double, 3> cut{}, retained{};
        for (double eta : {-node, node}) {
            const double y = cy + eta * w / 2;
            const double center = .26 + slope * y;
            const std::array edges{le + .1 * c, center - hw, center + hw, le + .9 * c};
            for (unsigned sector = 0; sector < 3; ++sector) {
                const double half = (edges[sector + 1] - edges[sector]) / 2;
                REQUIRE(half > 0);
                for (double xi : {-node, node}) {
                    const double x = edges[sector] + half * (1 + xi);
                    const auto target = pullback(x, y);
                    const auto p = locate(partition, target.chart);
                    // Reverse input order at half of the points. Ownership
                    // must follow the web id even when it appears second.
                    const auto bodies = xi < 0 ? std::array{web, cross} : std::array{cross, web};
                    const auto trim = pg_trim_web(rank, frame, p.triangle, p.location, bodies,
                                                  depth, web.id, limits);
                    REQUIRE(trim);
                    REQUIRE(trim->second);
                    const auto& a = trim->first;
                    const auto& b = *trim->second;
                    const auto& kept = a.moments ? a : b;
                    REQUIRE(bool(a.moments) != bool(b.moments));
                    REQUIRE(kept.id == (sector == 1 ? web.id : cross.id));
                    const double root = std::sqrt(real(trim->underside.g));
                    const auto value = [&](const PgRadical& r) {
                        return real(r.a) + real(r.b) * root;
                    };
                    REQUIRE(std::abs(value(trim->underside.position[0]) - x) < 1e-12);
                    REQUIRE(std::abs(value(trim->underside.position[1]) - y) < 1e-12);
                    REQUIRE(trim->bottom[2].a == trim->underside.position[2].a - depth);
                    REQUIRE(trim->bottom[2].b == trim->underside.position[2].b);
                    const auto& moments = *kept.moments;
                    REQUIRE(value(trim->shared_volume) == (sector == 1 ? value(moments[0]) : 0.));
                    for (unsigned i = 0; i < 3; ++i)
                        (sector == 1 ? cut : retained)[i] +=
                            w / 2 * half * target.inverse_jacobian * value(moments[i]);
                }
            }
        }
        // Projected crossing is a parallelogram. Integrate the vertical
        // extrusion independently of the reference chart and cut samples.
        const double overlap = w * w * std::hypot(1., slope);
        double power = d;
        for (unsigned i = 0; i < 3; ++i) {
            const double all = .8 * c * w * power / (i + 1);
            const double shared = overlap * power / (i + 1);
            REQUIRE(std::abs(cut[i] / shared - 1) < 1e-10);
            REQUIRE(std::abs(retained[i] / (all - shared) - 1) < 1e-10);
            REQUIRE(std::abs((retained[i] + cut[i]) / all - 1) < 1e-10);
            power *= d;
        }
    }
}
void check_all_members(unsigned n) {
    // A single background suffices for this geometric oracle; no global
    // basis size, skin-to-skin continuity or joint rank is inferred.
    const PgGraph graph{
        n,
        0,
        Q(1, 3),
        sweep,
        {{{1, 0}, Q(2, 75)}, {{0, 1}, Q(1, 25)}, {{2, 0}, Q(-2, 75)}, {{1, 1}, Q(-1, 75)}}};
    PgMesh mesh;
    mesh.nodes = {{0, 0}, {1, 0}, {Q(1, 2), 1}, {0, 1}};
    mesh.thickness.assign(4, Q(1, 1000));
    mesh.triangles = {{{0, 1, 2}}, {{0, 2, 3}}};
    for (unsigned i = 0; i < 8; ++i)
        mesh.layers.push_back({i + 1, Q(i, 4) - 1, Q(i + 1, 4) - 1});
    auto rank = rank_for(graph, mesh.nodes);
    const auto partition =
        PgPartition::make(rank, mesh, {200, 5000, 5000, 100000, 10000000, 4096, 128});
    REQUIRE(partition);
    unsigned count = 0;
    for (unsigned member = 0; member < 4; ++member) {
        const unsigned pieces = member == 0 ? 17 : member == 1 ? 6 : 5;
        const auto vertex = [&](unsigned index) {
            const Q v(index, pieces);
            const Q t = member ? Q(member, 4) : v;
            const Q station = member ? Q(1, 10) + Q(4, 5) * v : Q(13, 20);
            return PgPoint{station * (1 - t / 2), t};
        };
        for (unsigned i = 0; i < pieces; ++i) {
            CAPTURE(member, i);
            ++count;
            const PgWebSegment line{vertex(i), vertex(i + 1), Q(1, 1250)};
            for (int k : {-2, -1, 0, 1, 2}) {
                CAPTURE(k);
                auto chart = interpolate(line, Q(1, 2));
                // Inner samples at +/-0.2 mm and controls at +/-0.8 mm.
                const Q offset = k * std::abs(k) * Q(1, 5000);
                if (member)
                    chart.t += offset * 5 / 6;
                else
                    chart.s += offset * 5 / 2;
                const auto sample = locate(*partition, chart);
                auto x =
                    pg_web_position(rank, frame, sample.triangle, sample.location, line, limits);
                if (!x)
                    FAIL(static_cast<int>(x.error().code));
                REQUIRE(x->location ==
                        (std::abs(k) < 2 ? PgWebLocation::Interior : PgWebLocation::Outside));
                compare(*x, line, chart);
                // Upward rounded bound for the A5-04 gradient one-norm
                // (maximum at the inboard trailing corner).
                const Q max_slope = Q(17, 125);
                const Q rise = max_slope * Q(9, 10000);
                REQUIRE(x->minimum_depth >= Q(1, 2000) / (1 + max_slope * max_slope) - rise);
                REQUIRE(x->maximum_depth <= Q(1, 2000) + rise);
                if (x->location != PgWebLocation::Outside) {
                    const double depth =
                        real(x->depth.a) + real(x->depth.b) * std::sqrt(real(x->underside.g));
                    REQUIRE(depth >= real(x->minimum_depth));
                    REQUIRE(depth <= real(x->maximum_depth));
                }
                if (k == 0) {
                    const std::array piece{PgVerticalMember{count, line}};
                    const auto trim = pg_trim_web(rank, frame, sample.triangle, sample.location,
                                                  piece, Q(1, 40), std::nullopt, limits);
                    REQUIRE(trim);
                    REQUIRE(trim->first.moments);
                    REQUIRE(trim->bottom[2].a + Q(1, 40) == x->underside.position[2].a);
                    REQUIRE(trim->bottom[2].b == x->underside.position[2].b);
                    const Q g = x->underside.g;
                    const Q d = x->depth.a;
                    const Q b = x->depth.b;
                    REQUIRE(d * d != g * b * b);
                }
            }
        }
    }
    REQUIRE(count == 33);
    integrate_intersections(rank, *partition);
}
TEST_CASE("A5 web and rib pieces meet the underside within their finite widths",
          "[CN-D01][SH-D07]") {
    check_all_members(1);
}
TEST_CASE("A5 web and rib geometry uses the first candidate internal partition",
          "[.web-candidate][CN-D01][SH-D07]") {
    check_all_members(2);
}
TEST_CASE("Finite end face distinguishes exact boundaries and refuses invalid parents",
          "[CN-D01][N4-08]") {
    const std::array<PgPoint, 4> square{{{0, 0}, {0, 1}, {1, 1}, {1, 0}}};
    auto rank = rank_for({1, 0, 1, 0, {}}, square);
    const PgVolumeTriangle tri{
        0, 0, {{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}}, {Q(1, 100), Q(1, 100), Q(1, 100)}, -1, 1,
        1, 1};
    const PgWebSegment line{{Q(1, 8), Q(1, 8)}, {Q(3, 8), Q(1, 8)}, Q(1, 8)};
    const PgFrame rotated{{{{0, 0, 1}, {0, 1, 0}, {-1, 0, 0}}}, {4, -5, 6}, 1};
    const auto run = [&](PgVolumeLocation x, PgWebSegment web, PgReferenceLimits cap = limits,
                         std::stop_token stop = {}) {
        return pg_web_position(rank, rotated, tri, x, web, cap, stop);
    };
    const PgVolumeLocation mid{Q(1, 2), Q(1, 4), 0};
    auto x = run(mid, line);
    REQUIRE(x);
    REQUIRE(x->location == PgWebLocation::Interior);
    REQUIRE(x->depth.a + x->depth.b == Q(1, 200));
    const Q epsilon(1, boost::multiprecision::cpp_int(1) << 200);
    for (int i = -1; i <= 1; ++i) {
        auto side = run({mid.u, Q(3, 8) + i * epsilon, 0}, line);
        auto start = run({Q(1, 4) - i * epsilon, mid.v, 0}, line);
        REQUIRE(side);
        REQUIRE(start);
        const auto where = i < 0    ? PgWebLocation::Interior
                           : i == 0 ? PgWebLocation::Boundary
                                    : PgWebLocation::Outside;
        REQUIRE(side->location == where);
        REQUIRE(start->location == where);
    }
    auto bad = line;
    bad.thickness = 0;
    REQUIRE_FALSE(run(mid, bad));
    bad = line;
    bad.last = bad.first;
    REQUIRE_FALSE(run(mid, bad));
    bad.last.s = -1;
    REQUIRE_FALSE(run(mid, bad));
    REQUIRE_FALSE(run({0, 0, 1}, line));
    auto low = run(mid, line, {x->underside.visits - 1, limits.integer_bits});
    REQUIRE_FALSE(low);
    REQUIRE(low.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = run(mid, line, limits, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    REQUIRE(run(mid, line));
}
TEST_CASE("Vertical trims require unique ownership and preserve the supplied reference frame",
          "[CN-D01][CN-D06][N4-08]") {
    const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    auto rank = rank_for({1, 0, 1, 0, {}}, square);
    const PgVolumeTriangle tri{
        0, 0, {{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}}, {Q(1, 100), Q(1, 100), Q(1, 100)}, -1, 1,
        1, 1};
    const PgFrame rotated{{{{0, 0, 1}, {0, 1, 0}, {-1, 0, 0}}}, {4, -5, 6}, 1};
    const PgVerticalMember a{7, {{0, Q(1, 8)}, {1, Q(1, 8)}, Q(1, 8)}};
    const PgVerticalMember b{9, {{Q(1, 8), 0}, {Q(1, 8), 1}, Q(1, 8)}};
    const std::array bodies{a, b};
    const PgVolumeLocation mid{Q(1, 4), Q(1, 4), 0};
    const Q d(1, 40);
    const auto run = [&](std::span<const PgVerticalMember> pair, std::optional<std::uint64_t> owner,
                         PgReferenceLimits budget = limits, std::stop_token stop = {}) {
        return pg_trim_web(rank, rotated, tri, mid, pair, d, owner, budget, stop);
    };
    const auto x = run(bodies, 9);
    REQUIRE(x);
    REQUIRE_FALSE(x->first.moments);
    REQUIRE(x->second->moments);
    REQUIRE(x->bottom[0].a + x->bottom[0].b == 4 - Q(1, 200) - d);
    REQUIRE(x->bottom[1].a + x->bottom[1].b == Q(-39, 8));
    REQUIRE(x->bottom[2].a + x->bottom[2].b == Q(47, 8));
    const auto& m = *x->second->moments;
    REQUIRE(m[0].a + m[0].b == d);
    REQUIRE(m[1].a + m[1].b == d * d / 2);
    REQUIRE(m[2].a + m[2].b == d * d * d / 3);
    REQUIRE_FALSE(run({}, 7));
    REQUIRE_FALSE(run(std::array{a, b, a}, 7));
    REQUIRE_FALSE(run(std::array{a, a}, 7));
    REQUIRE_FALSE(run(bodies, 8));
    REQUIRE_FALSE(run(bodies, std::nullopt));
    REQUIRE_FALSE(run(std::array{a}, 7));
    REQUIRE_FALSE(pg_trim_web(rank, rotated, tri, mid, bodies, 0, 7, limits));
    const auto single = run(std::array{b}, std::nullopt);
    REQUIRE(single);
    REQUIRE(single->first.moments);
    REQUIRE_FALSE(single->second);
    auto outside = pg_trim_web(rank, rotated, tri, {0, 0, 0}, bodies, d, std::nullopt, limits);
    REQUIRE(outside);
    REQUIRE_FALSE(outside->first.moments);
    REQUIRE_FALSE(outside->second->moments);
    auto low = run(bodies, 9, {x->underside.visits - 1, limits.integer_bits});
    REQUIRE_FALSE(low);
    REQUIRE(low.error().code == Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = run(bodies, 9, limits, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    REQUIRE(run(bodies, 9));
}
} // namespace
