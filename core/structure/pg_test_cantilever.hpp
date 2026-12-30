#pragma once
#include "structure/pg_plate.hpp"
#include "structure/pg_plate_action.hpp"

#include <catch2/catch_test_macros.hpp>

#include <utility>

namespace uvlas::structure::cantilever_test {

using namespace uvlas::structure::shell;
using uvlas::numeric::Code;
using Q = Rational;
constexpr PgTraceLimits cap{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
constexpr PlateLimits plan{cap, cap};
template <class T>
T take(uvlas::numeric::Result<T> value) {
    if (!value)
        FAIL(value.error().operation.data()
             << " code " << static_cast<unsigned>(value.error().code));
    return std::move(*value);
}
struct Plate {
    PgTransform t;
    PgPartition p;
    PgFrame frame;
    PgSparseChart chart;
    PgValues reference;
    numeric::Array<Q> translation;
    [[nodiscard]] PlateTrial trial() const {
        return {chart, {chart.equations().data().blocks.at(0).physical, t, p, frame}, {12, 0}};
    }
    [[nodiscard]] PgValues free(const PgValues& x) const {
        PgValues out;
        out.reserve(chart.data().free_columns.size());
        for (auto j : chart.data().free_columns)
            out.push_back(x[j]);
        return out;
    }
    [[nodiscard]] PlateAction run(const PgValues& q, const PgValues& v,
                                  const PlateLoad& load) const {
        const auto id = chart.data().id;
        const auto r = free(q), dr = free(v);
        auto action = take(plate_action(trial(), {id, r}, {id, dr}, load, plan));
        REQUIRE(action.position == q);
        REQUIRE(action.direction == v);
        return action;
    }
    void mode(PgValues& v, unsigned field, unsigned axis, const Q& scale = 1) const {
        const auto coefficients = take(t.required(field));
        for (const auto& x : coefficients)
            v[x.column][axis] += scale * x.weight;
    }
};
inline Plate make_plate(const Q& h, bool split_tip = false, std::uint64_t physical = 87) {
    const auto dictionary =
        take(PgDictionary::make({1, 0, 1, 0, {}}, {21, 933, 10'000'000, 1'000'000, 2'000'000'000}));
    const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    auto b = take(PgRank::make(dictionary, square, {4, 4, 1'000'000'000, 128, 4}));
    PgMesh mesh{{{0, 0}, {1, 0}, {1, 1}, {0, 1}},
                {h, h, h, h},
                {{0, 1, 2}, {0, 2, 3}},
                {{7, -1, 1}},
                {},
                {}};
    if (split_tip) {
        mesh.nodes.push_back({1, Q(1, 2)});
        mesh.thickness.push_back(h);
        mesh.triangles = {{0, 1, 4}, {0, 4, 3}, {4, 2, 3}};
    }
    auto p = take(PgPartition::make(b, mesh, {100, 1000, 1000, 10000, 1000000, 4096, 0}));
    constexpr PgTransformLimits limits{1'000'000'000, 200'000'000'000};
    auto gram = take(PgPlate::integrate(std::move(b), {1, h}, 224, limits));
    auto t = take(std::move(gram).condition(256, 192, limits));
    const PgFrame f{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {}, 1};
    const auto& d = p.data();
    std::vector<PgTraceSegment> chain;
    for (std::size_t i = 0; i < d.edges.size(); ++i) {
        const auto& e = d.edges[i];
        const auto& a = d.vertices[e.first];
        const auto& z = d.vertices[e.second];
        if (e.domain && a.s == 0 && z.s == 0)
            chain.push_back({i, a.t, z.t, 0, 1});
    }
    REQUIRE(chain.size() == 2);
    const auto support = take(PgTrace::make({t, p, f, chain, {}}, nullptr, nullptr, cap));
    constexpr PgChartLimits chart_limits{cap, 1, 1, 1024, 1024, 1000000};
    auto g = take(PgGlobalConstraints::prepare(std::array{PgGlobalPatch{physical, t, p, f}},
                                               std::array{PgConstraintSource{38, support, 0, {}}},
                                               chart_limits));
    auto chart = take(PgSparseChart::prepare(std::move(g), chart_limits));
    return {std::move(t),
            std::move(p),
            f,
            std::move(chart),
            support.data().reference.values,
            support.data().translation};
}
} // namespace uvlas::structure::cantilever_test
