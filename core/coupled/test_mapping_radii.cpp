#include "coupled/mapping_radii.hpp"

#include <catch2/catch_test_macros.hpp>

#include <chrono>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using namespace uvlas::coupled::j1::mapping;
using uvlas::numeric::Code;
using Q = Scalar;
using Z = boost::multiprecision::cpp_int;
constexpr Limits cap{2, 65536, 10000};
struct Strip {
    std::vector<Field> points, velocity;
    std::vector<Station> stations;
    std::vector<Facet> facets;
    std::vector<std::array<std::size_t, 2>> edges;
    Input input;
    explicit Strip(std::size_t p)
        : points(4 * (p + 1)),
          velocity(2 * (p + 1)),
          stations(p),
          facets(6 * p),
          edges(2 * p + 1),
          input{1, 1, {1, 0, 0}, 1, 0, 0, points, velocity, stations, facets, edges} {}
};
TEST_CASE("PG changes at a single station only affect its normal equation", "[J1-D05][N4-07]") {
    Strip data(1);
    auto& x = data.input;
    for (std::size_t i = 0; i < 8; ++i)
        data.points[i].value = {i / 2, Q(i % 2, 2), 0};
    data.facets[0] = {true, {0, 3, 1}};
    data.facets[1] = {true, {0, 2, 3}};
    data.facets[2] = {false, {6, 5, 7}};
    data.facets[3] = {false, {6, 4, 5}};
    data.facets[4] = {false, {2, 7, 3}};
    data.facets[5] = {false, {2, 6, 7}};
    data.edges[0] = {0, 1};
    data.edges[1] = {1, 3};
    data.edges[2] = {0, 2};
    auto& s = data.stations[0];
    s.position.value = {Q(1, 2), Q(1, 4), 0};
    s.chord.value = {1, 0, 0};
    s.span.value = {0, 1, 0};
    const Q low(1, Z(1) << 100);
    s.velocity.direction_gap = low;
    auto out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) == low);
    REQUIRE(out->material_speed == std::vector<Q>(4));
    REQUIRE(out->vertex_force == std::vector<Q>(4));
    auto reject = [&](Code reason, Limits limits = cap, std::stop_token stop = {}) {
        const auto failed = propagate(x, limits, stop);
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == reason);
    };
    REQUIRE(propagate(x, {1, 101, out->actions}));
    reject(Code::ResourceExceeded, {1, 101, out->actions - 1});
    reject(Code::ResourceExceeded, {1, 100, out->actions});
    reject(Code::ResourceExceeded, {0, 101, out->actions});
    std::stop_source stop;
    stop.request_stop();
    reject(Code::Cancelled, cap, stop.get_token());
    REQUIRE(out->moment == 0);
    s.velocity.direction_gap = 0;
    x.stationary = true;
    x.wind_direction = 1;
    x.wind_direction_gap = low;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) == low);
    REQUIRE(out->trailing_speed == std::vector<Q>(2));
    REQUIRE(out->material_speed == std::vector<Q>(4));
    REQUIRE(out->vertex_force.at(0) > 0);
    x.trailing_only = true;
    reject(Code::InvalidInput);
    x.trailing_only = false;
    x.wind_direction_gap = -low;
    reject(Code::InvalidInput);
    x.wind_direction_gap = 0;
    s.span.gap = low;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) > 0);
    s.span.gap = 0;
    x.wind_direction = 0;
    x.wind_gap = low;
    x.direction_strength = 1;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->vertex_force.at(0) > 0);
    REQUIRE(out->normal_speed.at(0) == 0);
    s.span.direction = 1;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) > 0);
    x.wind_gap = -low;
    reject(Code::InvalidInput);
    s.span.direction = 0;
    x.wind_gap = 0;
    x.stationary = false;
    x.direction_strength = 1;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) == 0);
    REQUIRE(out->material_speed == std::vector<Q>(4));
    REQUIRE(out->vertex_force == std::vector<Q>(4));
    data.points[0].gap = low;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) > 0);
    for (const auto& y : out->material_speed)
        REQUIRE(y > 0);
    REQUIRE(out->vertex_force.at(0) > 0);
    x.direction_strength = 0;
    x.direction_rate = 1;
    out = propagate(x, cap);
    REQUIRE(out);
    REQUIRE(out->normal_speed.at(0) == 0);
    REQUIRE(out->material_speed == std::vector<Q>(4));
    REQUIRE(out->vertex_force.at(0) > 0);
    REQUIRE(out->moment > 0);
    // Translate both bound triangles by dx. At unit density and unit
    // circulation rate the exact moment changes by area*dx about y.
    x.strength = 0;
    for (unsigned i = 0; i < 4; ++i)
        data.points[i].gap = low;
    auto translated = propagate(x, cap);
    REQUIRE(translated);
    REQUIRE(translated->moment >= low / 2);
    for (unsigned i = 0; i < 4; ++i)
        data.points[i].gap = 0;
    x.strength = 1;
    data.points[0].gap = -low;
    reject(Code::InvalidInput);
    data.points[0].gap = 0;
    data.points[0].value = data.points[1].value;
    reject(Code::GeometryInvalid);
    data.points[0].value = {0, 0, 0};
    s.position.value[0] = 10;
    REQUIRE(propagate(x, cap));
    // At x=7.47 the projection onto x=3 is 4.47 away, within
    // 10g of sqrt(20). Distances to the vertices exceed sqrt(20).
    s.position.value[0] = Q(747, 100);
    s.position.gap = Q(3, 10000);
    reject(Code::PrecisionUnresolved);
    s.position.gap = 0;
    s.position.value[0] = Q(1, 2);
    s.span.value[1] = Q(1, 2) - low;
    reject(Code::PrecisionUnresolved);
    s.span.value[1] = 1;
    data.edges[0] = {3, 1};
    reject(Code::InvalidInput);
    data.edges[0] = {4, 1};
    reject(Code::InvalidInput);
    data.edges[0][0] = 0;
    data.facets[0].ids = {3, 0, 2};
    reject(Code::InvalidInput);
    data.facets[0].ids[0] = 8;
    reject(Code::InvalidInput);
}
TEST_CASE("Four age rows certify proximity per triangle without a diameter shortcut",
          "[J1-D05][N4-07]") {
    // Bound chord 1, released spacing 3/4, span 1/2. The diameter exceeds
    // 4 times a wake edge, but every target has a vertex within sqrt(13)
    // of every wake triangle, including both farthest outside corners.
    std::array<Field, 12> points{};
    std::array<Field, 4> velocity{};
    std::array<Station, 1> stations{};
    std::array<Facet, 10> facets{};
    const std::array<std::array<std::size_t, 2>, 3> edges{{{0, 1}, {1, 3}, {0, 2}}};
    for (std::size_t j = 0; j < 6; ++j) {
        const auto i = 2 * j;
        const Q x = j ? 1 + Q(3 * (j - 1), 4) : Q{};
        points[i].value = {x, 0, 0};
        points[i + 1].value = {x, Q(1, 2), 0};
        if (j < 5) {
            facets[i] = {!j, {i, i + 3, i + 1}};
            facets[i + 1] = {!j, {i, i + 2, i + 3}};
        }
    }
    auto& s = stations.front();
    s.position.value = {Q(1, 2), Q(1, 4), 0};
    s.chord.value = {1, 0, 0};
    s.span.value = {0, 1, 0};
    const Q tiny(1, Z(1) << 100);
    points[0].gap = tiny;
    Input in{1, 1, {1, 0, 0}, 1, 1, 0, points, velocity, stations, facets, edges, false, true};
    const auto widths = propagate(in, cap);
    REQUIRE(widths);
    REQUIRE(widths->material_speed.size() == 8);
    REQUIRE(widths->trailing_speed.size() == 2);
    for (const auto& w : widths->material_speed)
        REQUIRE(w > 0);
    in.stationary = false;
    REQUIRE(propagate(in, cap));
    in.trailing_only = true;
    const auto birth = propagate(in, cap);
    REQUIRE(birth);
    REQUIRE(birth->trailing_speed == widths->trailing_speed);
    in.trailing_only = false;
    // Last face starts at 13/4. A target at -1/2 is outside the cutoff.
    s.position.value[0] = Q(-1, 2);
    const auto far = propagate(in, cap);
    REQUIRE(far);
    REQUIRE(propagate(in, {cap.panels, cap.input_bits, far->actions}));
    const auto exhausted = propagate(in, {cap.panels, cap.input_bits, far->actions - 1});
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
    s.position.value[0] = Q(1, 2);
    points[0].gap = Q(1, 20);
    REQUIRE_FALSE(propagate(in, cap));
    points[0].gap = tiny;
    in.facets = in.facets.first(8);
    REQUIRE_FALSE(propagate(in, cap));
}
TEST_CASE("Complete wake rows share the static contour bound without changing the dynamic cutoff",
          "[J1-D04][J1-D05][N4-07]") {
    for (std::size_t rows : {1U, 3U, 8U}) {
        CAPTURE(rows);
        Strip data(1);
        auto& x = data.input;
        data.points.resize(2 * (rows + 2));
        data.facets.resize(2 * (rows + 1));
        x.points = data.points;
        x.facets = data.facets;
        for (std::size_t j = 0; j < rows + 2; ++j) {
            const auto i = 2 * j;
            const Q offset = j ? 1 + Q(3 * (j - 1), 8) : Q{};
            data.points[i].value = {offset, 0, 0};
            data.points[i + 1].value = {offset, Q(1, 2), 0};
            if (j <= rows) {
                data.facets[i] = {j == 0, {i, i + 3, i + 1}};
                data.facets[i + 1] = {j == 0, {i, i + 2, i + 3}};
            }
        }
        data.edges[0] = {0, 1};
        data.edges[1] = {1, 3};
        data.edges[2] = {0, 2};
        auto& station = data.stations.front();
        station.position.value = {Q(1, 2), Q(1, 4), 0};
        station.chord.value = {1, 0, 0};
        station.span.value = {0, 1, 0};
        data.points[0].gap = Q(1, Z(1) << 100);
        x.direction_strength = 1;
        x.stationary = true;
        const auto stat = propagate(x, cap);
        REQUIRE(stat);
        REQUIRE(stat->material_speed.size() == 2 * rows);
        REQUIRE(stat->trailing_speed.size() == 2);
        for (const auto& gap : stat->material_speed)
            REQUIRE(gap > 0);
        x.stationary = false;
        if (rows == 8) {
            // The leading-edge midpoint is exactly 5/2 from the
            // vertical edge at x=5/2. Both endpoints are separated.
            data.points[0].value[0] = Q(-1, 100);
            data.points[1].value[0] = Q(1, 100);
            const auto dynamic = propagate(x, cap);
            REQUIRE_FALSE(dynamic);
            REQUIRE(dynamic.error().code == Code::PrecisionUnresolved);
            REQUIRE(std::string(dynamic.error().operation.data()) == "mapping.far");
            data.points[0].value[0] = Q(1, 100);
            REQUIRE(propagate(x, cap));
            station.position.value = {Q(9, 8), Q(1, 4), Q(5, 2)};
            REQUIRE_FALSE(propagate(x, cap));
            station.position.value[2] += Q(1, 1000);
            REQUIRE(propagate(x, cap));
            station.position.value[2] -= Q(2, 1000);
            REQUIRE(propagate(x, cap));
        } else
            REQUIRE(propagate(x, cap));
        x.stationary = true;
        x.points = x.points.first(data.points.size() - 1);
        const auto partial = propagate(x, cap);
        REQUIRE_FALSE(partial);
        REQUIRE(partial.error().code == Code::InvalidInput);
        x.points = data.points;
        x.facets = x.facets.first(data.facets.size() - 1);
        REQUIRE_FALSE(propagate(x, cap));
    }
}
TEST_CASE("All PG mapping contributions reproduce the independently rounded physical rows",
          "[.mapping-replay][J1-D05][N4-07]") {
    using Clock = std::chrono::steady_clock;
    const Z scale = Z(1) << 192;
    std::size_t p{};
    REQUIRE(bool(std::cin >> p));
    REQUIRE((p == 1 || p == 2));
    Strip data(p);
    auto& x = data.input;
    auto read = []() {
        std::string token;
        if (!(std::cin >> token))
            throw std::runtime_error("truncated mapping");
        return Q(token);
    };
    auto read_vector = [&](Vector& v) {
        for (auto& y : v)
            y = read();
    };
    auto read_field = [&](Field& field) {
        field.direction = read();
        field.gap = read();
        field.direction_gap = read();
    };
    x.radius = read();
    const Q step = read();
    x.density = read();
    read_vector(x.wind);
    x.strength = read();
    for (std::size_t i = 0; i < data.points.size(); ++i) {
        std::size_t id{};
        REQUIRE(bool(std::cin >> id));
        REQUIRE(id == i);
        read_vector(data.points[i].value);
    }
    for (auto& f : data.facets)
        REQUIRE(bool(std::cin >> f.bound >> f.ids[0] >> f.ids[1] >> f.ids[2]));
    for (auto& e : data.edges)
        REQUIRE(bool(std::cin >> e[0] >> e[1]));
    for (auto& s : data.stations) {
        read_vector(s.position.value);
        read_vector(s.chord.value);
        read_vector(s.span.value);
        read_vector(s.velocity.value);
    }
    const auto n = data.velocity.size(), order = 216 + p + 3 * n;
    std::vector<Q> shape(72 * n);
    for (auto& y : shape)
        y = read();
    Clock::duration elapsed{};
    for (std::size_t j = 0; j <= order; ++j) {
        CAPTURE(j);
        x.direction_strength = read();
        x.direction_rate = read();
        for (std::size_t i = n; i < 2 * n; ++i)
            data.points[i].direction = read();
        for (std::size_t i = 0; i < n; ++i) {
            read_field(data.points[i]);
            read_field(data.velocity[i]);
        }
        for (auto& s : data.stations) {
            read_field(s.position);
            read_field(s.velocity);
            read_field(s.chord);
            read_field(s.span);
        }
        const auto begin = Clock::now();
        const auto out = propagate(x, cap);
        elapsed += Clock::now() - begin;
        REQUIRE(out);
        auto compare = [&](const Q& width, std::size_t repeat) {
            const Z den = denominator(width), width_up = (scale * numerator(width) + den - 1) / den;
            for (std::size_t i = 0; i < repeat; ++i) {
                const Q reference = read();
                REQUIRE(reference == width_up);
            }
        };
        for (std::size_t k = 0; k < 72; ++k) {
            Q width{};
            for (std::size_t i = 0; i < n; ++i)
                width += abs(shape[k * n + i]) * out->vertex_force.at(i);
            compare(width, 3);
        }
        for (const auto& y : out->normal_speed)
            compare(y, 1);
        for (std::size_t i = 0; i < n; ++i)
            compare(out->material_speed.at(i) * (i < p + 1 ? Q(1) : Q(step / 2)), 3);
    }
    std::string extra;
    REQUIRE_FALSE(std::cin >> extra);
    std::cout << "propagate " << order + 1 << " " << std::chrono::duration<double>(elapsed).count()
              << " s\n";
}
} // namespace
