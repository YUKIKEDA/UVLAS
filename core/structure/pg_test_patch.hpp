#pragma once
#include "structure/pg_trace.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace uvlas::structure::trace_test {
using uvlas::numeric::Code;
using Q = Rational;
constexpr PgTraceLimits budget{10000, 1000000, 1'000'000'000, 1'000'000'000, 4096};
struct Patch {
    PgTransform transform;
    PgPartition partition;
    PgFrame frame;
    std::vector<PgTraceSegment> segments;
    [[nodiscard]] PgTraceSide side(std::optional<std::uint64_t> layer = std::nullopt) const {
        return {transform, partition, frame, segments, layer};
    }
};
inline Patch patch(bool right, const Coefficients& height = {}) {
    const auto d =
        PgDictionary::make({1, 0, 1, 0, height}, {21, 933, 10'000'000, 1'000'000, 2'000'000'000});
    REQUIRE(d);
    const std::array<PgPoint, 4> square{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
    auto b = PgRank::make(*d, square, {4, 4, 1'000'000'000, 128, 4});
    REQUIRE(b);
    const Q top = right ? 3 : 1;
    const PgMesh mesh{{{0, 0}, {1, 0}, {1, 1}, {0, 1}},
                      {1, 1, top, top},
                      {{0, 1, 2}, {0, 2, 3}},
                      {{21, -1, Q(3, 4)}, {22, Q(3, 4), 1}},
                      {},
                      {}};
    auto partition = PgPartition::make(*b, mesh, {100, 1000, 1000, 10000, 1000000, 4096, 0});
    REQUIRE(partition);
    const auto n = b->data().basis.size();
    std::vector<PgBound> gram(n * (n + 1) / 2);
    for (std::size_t j = 0; j < n; ++j)
        gram[j * (j + 1) / 2 + j] = {4, 4};
    // R = [2,1;0,2], so the certified T has a negative off-diagonal.
    gram[1] = {2, 2};
    gram[2] = {5, 5};
    auto transform =
        PgTransform::generate(std::move(*b), gram, 0, 80, 80, {1'000'000'000, 1'000'000'000});
    REQUIRE(transform);
    PgFrame f{{{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}}, {right ? 1 : 0, 0, 0}, right ? 2 : 1};
    const auto& p = partition->data();
    std::vector<PgTraceSegment> segments;
    for (std::size_t i = 0; i < p.edges.size(); ++i) {
        const auto& e = p.edges[i];
        const auto& a = p.vertices[e.first];
        const auto& z = p.vertices[e.second];
        if (!e.domain || a.s != z.s || a.s != (right ? 0 : 1))
            continue;
        if (!right)
            segments.push_back({i, a.t, z.t, 0, 1});
        else if (a.t == 0) {
            segments.push_back({i, 0, Q(1, 4), 0, Q(1, 4)});
            segments.push_back({i, Q(1, 4), 1, Q(1, 4), 1});
        }
    }
    REQUIRE(segments.size() == 2);
    return {std::move(*transform), std::move(*partition), std::move(f), std::move(segments)};
}
inline void plus(PgTriple& result, const PgTriple& x, const Q& weight) {
    for (unsigned i = 0; i < 3; ++i)
        result[i] += weight * x[i];
}
inline Q dot(std::span<const PgTriple> a, std::span<const PgTriple> b) {
    REQUIRE(a.size() == b.size());
    Q sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        for (unsigned c = 0; c < 3; ++c)
            sum += a[i][c] * b[i][c];
    return sum;
}
inline numeric::Array<PgTriple> coordinates(std::size_t n) {
    numeric::Array<PgTriple> x;
    x.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        x.push_back({Q(i % 11, 7), -Q(i + 1, 13), Q(i * i + 1, 19)});
    return x;
}
template <class T>
void rejects(const T& result, Code expected) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == expected);
}
} // namespace uvlas::structure::trace_test
