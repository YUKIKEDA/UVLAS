#include "structure/pg_plate.hpp"
#include "structure/pg_reference.hpp"

#include <Eigen/LU>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <utility>

namespace {
using namespace uvlas::structure;
using uvlas::numeric::Code;
using Q = Rational;
constexpr PgReferenceLimits limits{10000, 32768};
PgRank select(const PgGraph& graph, std::span<const PgPoint> domain = {}) {
    const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    if (domain.empty())
        domain = square;
    const auto d = PgDictionary::make(graph, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    auto rank = PgRank::make(*d, domain, {16, 1000, 1'000'000'000, 128, 4});
    REQUIRE(rank);
    return std::move(*rank);
}
PgFrame frame() {
    return {{{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}}}, {3, 4, 5}, 2};
}
PgVolumeTriangle triangle() {
    return {0, 0, {{{0, 0}, {Q(1, 2), 0}, {0, Q(1, 2)}}}, {Q(1, 8), Q(3, 16), Q(1, 4)}, -Q(1, 2), 1,
            7, 9};
}
PgBasisIndex selected(const PgRank& b, unsigned candidate) {
    const auto& set = b.data().selected;
    const auto pos = std::ranges::find(set, candidate);
    REQUIRE(pos != set.end());
    return {static_cast<unsigned>(pos - set.begin())};
}
Q flat(const PgRadical& x) {
    return x.a + x.b;
}
TEST_CASE("Plane N and G include physical scaling, rotation and a thickness kink",
          "[pg][SH-D02][SH-D07]") {
    const auto b = select({1, 0, 1, 0, {}});
    const auto f = frame();
    const auto t = triangle();
    const PgVolumeLocation p{1, 0, 1};
    const auto x = pg_reference(b, selected(b, 0), f, t, p, limits);
    REQUIRE(x);
    REQUIRE(x->g == 1);
    REQUIRE(x->chart == PgPoint{Q(1, 2), 0});
    REQUIRE(x->thickness == Q(3, 16));
    REQUIRE(x->thickness_s == Q(1, 8));
    REQUIRE(x->thickness_t == Q(1, 4));
    REQUIRE(flat(x->position[0]) == 3);
    REQUIRE(flat(x->position[1]) == 5);
    REQUIRE(flat(x->position[2]) == 5 + Q(3, 32));
    REQUIRE(flat(x->determinant) == Q(3, 8));
    REQUIRE(x->lower_bound == Q(1, 16));
    REQUIRE(flat(x->value) == Q(1, 2));
    REQUIRE(flat(x->gradient[0]) == 0);
    REQUIRE(flat(x->gradient[1]) == Q(1, 2));
    REQUIRE(flat(x->gradient[2]) == 0);
    const auto normal = selected(b, 29);
    const auto left = pg_reference(b, normal, f, t, p, limits);
    REQUIRE(left);
    auto other = t;
    other.cell_s = 1;
    other.piece = 10;
    for (auto& v : other.vertices)
        v.s += Q(1, 2);
    other.thickness = {Q(3, 16), Q(1, 8), Q(5, 16)};
    const auto right = pg_reference(b, normal, f, other, {0, 0, 1}, limits);
    REQUIRE(right);
    REQUIRE(left->chart == right->chart);
    REQUIRE(flat(left->value) == Q(3, 64));
    REQUIRE(flat(right->value) == flat(left->value));
    REQUIRE(flat(left->derivative[0]) == Q(1, 32));
    REQUIRE(flat(right->derivative[0]) == -Q(1, 32));
    for (const auto* side : {&*left, &*right}) {
        REQUIRE(flat(side->gradient[0]) == 0);
        REQUIRE(flat(side->gradient[1]) == 0);
        REQUIRE(flat(side->gradient[2]) == Q(1, 2));
    }
}
// Independent evaluation of the quartic graph, original sparse columns
// and the volume map. Differentiate point values by symmetric differences,
// then solve the transposed physical system instead of using cofactors.
using Vec = Eigen::Vector3d;
using Mat = Eigen::Matrix3d;
using Sample = Eigen::Vector4d;
double real(const Q& x) {
    return x.convert_to<double>();
}
double poly(const Coefficients& c, double u, double v) {
    double sum = 0;
    for (const auto& [k, x] : c)
        sum += real(x) * std::pow(u, static_cast<int>(k.first)) *
               std::pow(v, static_cast<int>(k.second));
    return sum;
}
Sample sample(const PgDictionaryData& d, const PgMap& map, const Vec& point) {
    const double s = point[0], t = point[1], z = point[2], h = (1 + s + 2 * t) * z / 32;
    const double f = s * t - t * t / 2 + s * s * s * t / 7;
    const double fx = (t + 3 * s * s * t / 7) * 1.25, fy = s - t + s * s * s / 7 - 0.15 * fx;
    const Vec k{-fx, -fy, 1};
    const double norm = k.norm();
    const Vec center{-t, -1. / 3 + 0.8 * s + 0.15 * t, f};
    const Vec base = Vec{3, 4, 5} + 2 * center + 2 * h * Vec{fy, -fx, 1} / norm;
    double n = 0;
    for (const auto& w : map) {
        const auto& c = d.cells.front().columns.at(w.column);
        const double u = 4 * s - 1, v = 4 * t - 1;
        n += real(w.weight) * (poly(c.r, u, v) + h * poly(c.p, u, v) / (norm * norm * norm) +
                               h * h * poly(c.c, u, v) / 2);
    }
    return {base[0], base[1], base[2], n};
}
void close(double actual, double expected) {
    REQUIRE(std::abs(actual - expected) <= 1e-8 * std::max(1., std::abs(expected)));
}
TEST_CASE("Quartic PG columns agree with independent volume derivatives and a Cartesian solve",
          "[pg][SH-D01][SH-D02][SH-D03][N4-06]") {
    const PgGraph graph{
        1, -Q(1, 3), Q(4, 5), Q(3, 20), {{{1, 1}, 1}, {{0, 2}, -Q(1, 2)}, {{3, 1}, Q(1, 7)}}};
    const auto d = PgDictionary::make(graph, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    const auto b = select(graph);
    const PgVolumeLocation p{Q(1, 4), Q(1, 2), Q(3, 4)};
    const Vec point{0.125, 0.25, 0.625};
    constexpr double delta = 0.0001;
    for (unsigned j = 0; j < b.data().selected.size(); ++j) {
        CAPTURE(j);
        const auto result = pg_reference(b, {j}, frame(), triangle(), p, limits);
        REQUIRE(result);
        const auto evaluate = [&](const PgRadical& x) {
            return real(x.a) + real(x.b) * std::sqrt(real(result->g));
        };
        const auto& map = b.data().maps.at(b.data().selected[j]);
        const auto at = [&](const Vec& x) { return sample(d->data(), map, x); };
        const Sample center = at(point);
        close(evaluate(result->value), center[3]);
        Mat jacobian;
        Vec partial;
        for (unsigned a = 0; a < 3; ++a) {
            Vec e = Vec::Zero();
            e[a] = delta;
            const Sample derivative =
                (at(point - 2 * e) - 8 * at(point - e) + 8 * at(point + e) - at(point + 2 * e)) /
                (12 * delta);
            jacobian.col(a) = derivative.head<3>();
            partial[a] = derivative[3];
            close(evaluate(result->position[a]), center[a]);
            close(evaluate(result->derivative[a]), partial[a]);
            for (unsigned i = 0; i < 3; ++i)
                close(evaluate(result->jacobian[i][a]), jacobian(i, a));
        }
        close(evaluate(result->determinant), jacobian.determinant());
        REQUIRE(real(result->lower_bound) > 0);
        REQUIRE(real(result->lower_bound) <= jacobian.determinant());
        const Vec gradient = jacobian.transpose().partialPivLu().solve(partial);
        for (unsigned i = 0; i < 3; ++i)
            close(evaluate(result->gradient[i]), gradient[i]);
    }
}
void rejects(const PgRank& b, Code code, const PgFrame& f, const PgVolumeTriangle& t,
             const PgVolumeLocation& p, PgReferenceLimits budget = limits,
             const std::stop_token& token = {}) {
    const auto result = pg_reference(b, {0}, f, t, p, budget, token);
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
TEST_CASE("PG point distinguishes invalid geometry, failed bounds and resource limits",
          "[pg][SH-D07][N4-02][N4-08]") {
    const auto b = select({1, 0, 1, 0, {{{2, 0}, 1}}});
    auto f = frame();
    f.length = 1;
    auto t = triangle();
    t.lower = -1;
    t.thickness = {1, 1, 1};
    rejects(b, Code::PrecisionUnresolved, f, t, {0, 0, Q(1, 2)});
    rejects(b, Code::GeometryInvalid, f, t, {0, 0, 1});
    t.thickness = {2, 2, 2};
    rejects(b, Code::GeometryInvalid, f, t, {0, 0, 1});
    t.thickness = {Q(1, 2), Q(1, 2), Q(1, 2)};
    const PgVolumeLocation p{0, 0, 1};
    const auto result = pg_reference(b, {0}, f, t, p, limits);
    REQUIRE(result);
    REQUIRE(flat(result->determinant) == Q(1, 8));
    REQUIRE(result->lower_bound == Q(9, 256));
    const auto visits = result->visits;
    REQUIRE(pg_reference(b, {0}, f, t, p, {visits, limits.integer_bits}));
    rejects(b, Code::ResourceExceeded, f, t, p, {visits - 1, limits.integer_bits});
    rejects(b, Code::ResourceExceeded, f, t, p, {limits.visits, 1});
    std::stop_source stop;
    stop.request_stop();
    rejects(b, Code::Cancelled, f, t, p, limits, stop.get_token());
    const auto invalid =
        pg_reference(b, {static_cast<unsigned>(b.data().basis.size())}, f, t, p, limits);
    REQUIRE_FALSE(invalid);
    REQUIRE(invalid.error().code == Code::InvalidInput);
    rejects(b, Code::InvalidInput, f, t, {1, 1, 0});
    rejects(b, Code::InvalidInput, f, t, {0, 0, 2});
    f.rotation[2][2] = -1;
    rejects(b, Code::GeometryInvalid, f, t, p);
    f.rotation[2][2] = 2;
    rejects(b, Code::GeometryInvalid, f, t, p);
    f = frame();
    t.cell_s = 1;
    rejects(b, Code::InvalidInput, f, t, p);
    t.cell_s = 0;
    t.thickness[1] = 0;
    rejects(b, Code::InvalidInput, f, t, p);
    t = triangle();
    std::swap(t.vertices[0], t.vertices[1]);
    rejects(b, Code::GeometryInvalid, f, t, p);
    REQUIRE(result->triangle.thickness[0] == Q(1, 2));
    REQUIRE(result->frame.length == 1);
}
TEST_CASE("A triangle crossing a notch is outside the selected patch", "[pg][SH-D07]") {
    const std::array<PgPoint, 8> polygon{{{0, 0},
                                          {Q(1, 8), 0},
                                          {Q(1, 8), Q(1, 8)},
                                          {Q(1, 4), Q(1, 8)},
                                          {Q(1, 4), 0},
                                          {1, 0},
                                          {1, 1},
                                          {0, 1}}};
    const auto b = select({1, 0, 1, 0, {}}, polygon);
    // Vertices and centroid belong to D but the bottom edge crosses the cut.
    rejects(b, Code::InvalidInput, frame(), triangle(), {0, 0, 0});
    auto valid = triangle();
    valid.vertices[1].s = Q(1, 8);
    REQUIRE(pg_reference(b, {0}, frame(), valid, {0, 0, 0}, limits));
}
TEST_CASE("A repeated director knot retains its two one-sided polynomial derivatives",
          "[pg][SH-D02][SH-D03][SH-D07]") {
    const auto b = select({2, 0, 1, 0, {}});
    const auto& source = b.data().source;
    const auto col = std::ranges::find_if(
        source, [](const auto& item) { return item.kind == PgKind::Director && item.index == 10; });
    REQUIRE(col != source.end());
    const auto& map = b.data().coordinates.at(33 + static_cast<std::size_t>(col - source.begin()));
    for (const bool left : {true, false}) {
        const Q start = left ? Q(1, 4) : Q(1, 2);
        const PgVolumeTriangle t{left ? 1U : 2U,
                                 0,
                                 {{{start, 0}, {start + Q(1, 4), 0}, {start, Q(1, 4)}}},
                                 {Q(1, 2), Q(1, 2), Q(1, 2)},
                                 -1,
                                 1,
                                 3,
                                 7};
        const PgVolumeLocation p{left ? 1 : 0, 0, 1};
        Q n = 0, ds = 0, gy = 0;
        for (const auto& w : map) {
            const auto r = pg_reference(b, {w.column}, frame(), t, p, limits);
            REQUIRE(r);
            n += w.weight * flat(r->value);
            ds += w.weight * flat(r->derivative[0]);
            gy += w.weight * flat(r->gradient[1]);
        }
        // At t=0, director index (2,0) is (2s)^2 on the left and
        // (2-2s)^2 on the right. h=1/8 and physical Y=4+2s.
        REQUIRE(n == Q(1, 8));
        REQUIRE(ds == (left ? Q(1, 2) : -Q(1, 2)));
        REQUIRE(gy == (left ? Q(1, 4) : -Q(1, 4)));
    }
}
constexpr PgReferenceLimits many{50'000'000, 8192};
constexpr std::uint64_t bytes = 100'000'000;
PgTransform plate_basis() {
    constexpr PgTransformLimits plan{bytes, 1'000'000'000};
    auto plate = PgPlate::integrate(select({1, -Q(2, 7), Q(3, 4), Q(2, 5), {{{0, 0}, Q(1, 5)}}}),
                                    {2, Q(1, 8)}, 224, plan);
    REQUIRE(plate);
    auto result = std::move(*plate).condition(256, 192, plan);
    REQUIRE(result);
    return std::move(*result);
}
PgSample sample(bool top) {
    auto t = triangle();
    t.thickness.fill(Q(1, 8));
    t.lower = top ? 0 : -1;
    t.upper = top ? 1 : 0;
    t.layer = top ? 7 : 3;
    return {t, {Q(1, 3), Q(1, 4), top ? 0 : 1}};
}
TEST_CASE("Conditioned PG volume rows recover the physical identity and rigid translations",
          "[pg][SH-D02][SH-D03][SH-D07][N4-06]") {
    const auto t = plate_basis();
    const auto f = frame();
    std::array points{sample(true), sample(false), sample(true), sample(false)};
    points[3].location = {0, 1, 0};
    const auto result = pg_samples(t, f, points, many, bytes);
    REQUIRE(result);
    REQUIRE(result->columns == t.basis().basis.size());
    REQUIRE(result->geometry.size() == points.size());
    REQUIRE(result->shapes.size() == points.size() * result->columns);
    for (std::size_t p = 0; p < points.size(); ++p) {
        const auto& geo = result->geometry[p];
        REQUIRE(geo.triangle.layer == points[p].triangle.layer);
        REQUIRE(geo.visits > 0U);
        REQUIRE(geo.visits < result->visits);
        REQUIRE(flat(geo.determinant) == Q(3, 16));
        for (unsigned mode : {0U, 1U, 2U, 30U}) {
            auto w = t.required(mode);
            REQUIRE(w);
            // Position contains both the midsurface and its through-thickness director.
            if (mode < 3) {
                const auto director = t.required(27 + mode);
                REQUIRE(director);
                w->insert(w->end(), director->begin(), director->end());
            }
            Q value{};
            PgTriple gradient{};
            for (const auto& a : *w) {
                const auto& shape = result->shapes[p * result->columns + a.column];
                value += a.weight * flat(shape.value);
                for (unsigned k = 0; k < 3; ++k)
                    gradient[k] += a.weight * flat(shape.gradient[k]);
            }
            const PgPoint st{points[p].location.u / 2, points[p].location.v / 2};
            const std::array<Q, 3> chart{-Q(2, 7) + Q(3, 4) * st.s + Q(2, 5) * st.t, st.t,
                                         Q(1, 5) + (p == 3 ? -Q(1, 32) : Q(0))};
            REQUIRE(value == (mode == 30 ? Q(1) : chart[mode]));
            for (unsigned k = 0; k < 3; ++k) {
                const Q expected = mode == 30 ? Q(0) : Q(f.rotation[k][mode] / f.length);
                REQUIRE(gradient[k] == expected);
            }
        }
    }
    for (std::size_t i = 0; i < result->columns; ++i) {
        for (std::size_t j : {1U, 2U}) {
            const auto& a = result->shapes[i];
            const auto& b = result->shapes[j * result->columns + i];
            REQUIRE(flat(a.value) == flat(b.value));
            for (unsigned k = 0; k < 3; ++k)
                REQUIRE(flat(a.gradient[k]) == flat(b.gradient[k]));
        }
    }
}
TEST_CASE("No partial PG sample batch escapes a failed point or a short budget",
          "[pg][N4-02][N4-08]") {
    const auto t = plate_basis();
    const auto f = frame();
    std::array points{sample(true), sample(false)};
    const auto empty = pg_samples(t, f, {}, {}, 0);
    REQUIRE(empty);
    REQUIRE(empty->columns == t.basis().basis.size());
    REQUIRE(empty->visits == 0U);
    REQUIRE(empty->shapes.empty());
    const auto reject = [&](Code code, PgReferenceLimits lim, std::uint64_t count,
                            const std::stop_token& stop = {}) {
        const auto result = pg_samples(t, f, points, lim, count, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    reject(Code::ResourceExceeded, many, bytes / 1000);
    reject(Code::ResourceExceeded, {many.visits, 1}, bytes);
    std::stop_source stopped;
    stopped.request_stop();
    reject(Code::Cancelled, many, bytes, stopped.get_token());
    points[1].location.depth = 2;
    reject(Code::InvalidInput, many, bytes);
    points[1].location.depth = 1;
    const auto ok = pg_samples(t, f, points, many, bytes);
    REQUIRE(ok);
    reject(Code::ResourceExceeded, {ok->visits - 1, many.integer_bits}, bytes);
    REQUIRE(pg_samples(t, f, points, {ok->visits, many.integer_bits}, bytes));
}
} // namespace
