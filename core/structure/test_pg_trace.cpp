#include "structure/pg_trace.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace {
using namespace uvlas::structure;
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
Patch patch(bool right, const Coefficients& height = {}) {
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
Q power(const Q& x, unsigned k) {
    Q result = 1;
    for (unsigned i = 0; i < k; ++i)
        result *= x;
    return result;
}
void plus(PgTriple& result, const PgTriple& x, const Q& weight) {
    for (unsigned i = 0; i < 3; ++i)
        result[i] += weight * x[i];
}
PgTriple sample(const Patch& p, const Q& y, const Q& z, std::span<const PgTriple> state) {
    const auto& d = p.partition.data();
    const bool right = p.frame.length == 2;
    const Q t = right ? Q(y / 2) : y;
    for (const auto& face : d.lateral) {
        if (face.layer_index != 0)
            continue;
        const auto& e = d.edges[face.edge];
        const auto& a = d.vertices[e.first];
        const auto& b = d.vertices[e.second];
        if (a.s != b.s || a.s != (right ? 0 : 1) || t < a.t || t > b.t)
            continue;
        const auto& v = d.volumes.at(face.volume);
        const Q x = e.left ? Q((t - a.t) / (b.t - a.t)) : Q((b.t - t) / (b.t - a.t));
        const Q depth = 2 * z / (right ? Q(1 + y) : Q(1));
        const PgVolumeLocation loc{(1 - x) * face.start_uv.s + x * face.end_uv.s,
                                   (1 - x) * face.start_uv.t + x * face.end_uv.t,
                                   (depth - v.lower) / (v.upper - v.lower)};
        const std::array<PgSample, 1> points{{{v, loc}}};
        const auto values =
            pg_samples(p.transform, p.frame, points, {10000000, 4096}, 1'000'000'000);
        REQUIRE(values);
        const auto& geometry = values->geometry.front();
        REQUIRE(geometry.chart.t == t);
        REQUIRE(geometry.g == 1);
        PgTriple out{};
        for (std::size_t i = 0; i < state.size(); ++i) {
            const auto& phi = values->shapes.at(i).value;
            plus(out, state[i], phi.a + phi.b);
        }
        return out;
    }
    throw std::logic_error("missing exterior volume");
}
PgTriple evaluate(const PgTraceData& d, const PgTraceAction& y, std::size_t piece, const Q& u,
                  const Q& z) {
    PgTriple out{};
    for (std::size_t i = 0; i < d.original.size(); ++i) {
        const auto& row = d.original[i];
        if (row.piece != piece)
            continue;
        const auto factor = power(u, row.degree) * power(z, static_cast<unsigned>(row.field));
        plus(out, y.product[i], factor);
    }
    return out;
}
Q dot(std::span<const PgTriple> a, std::span<const PgTriple> b) {
    REQUIRE(a.size() == b.size());
    Q sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        for (unsigned c = 0; c < 3; ++c)
            sum += a[i][c] * b[i][c];
    return sum;
}
std::vector<PgTriple> coordinates(std::size_t n) {
    std::vector<PgTriple> x;
    x.reserve(n);
    for (std::size_t i = 0; i < n; ++i)
        x.push_back({Q(i % 11, 7), -Q(i + 1, 13), Q(i * i + 1, 19)});
    return x;
}
void work_identity(const PgTrace& trace, const PgTraceState& q, const PgTraceAction& action) {
    const auto& d = trace.data();
    const auto raw = coordinates(d.original.size());
    const auto force = trace.transpose(raw, budget);
    REQUIRE(force);
    const Q lhs = dot(raw, action.product);
    REQUIRE(lhs != 0);
    REQUIRE(lhs == dot(force->values, q.values));
    const auto reduced = coordinates(d.normalized.size());
    const auto restored = trace.restore(reduced, budget);
    REQUIRE(restored);
    const auto physical = trace.transpose(*restored, budget);
    REQUIRE(physical);
    std::vector<PgTriple> expected(q.values.size());
    for (std::size_t i = 0; i < reduced.size(); ++i) {
        const auto& r = d.normalized[i];
        REQUIRE(r.terms.front().weight == 1);
        for (const auto& term : r.terms)
            plus(expected[term.column], reduced[i], term.weight);
    }
    REQUIRE(expected == physical->values);
    for (std::size_t j = 0; j < restored->size(); ++j) {
        const auto& r = d.original[j];
        PgTriple target{};
        if (d.normalized[r.normalized].first == j)
            plus(target, reduced[r.normalized], 1 / r.scale);
        REQUIRE(target == restored->at(j));
    }
}
TEST_CASE("PG joint reproduces all thickness powers at common physical depths",
          "[pg][SH-D05][SH-D06]") {
    const auto a = patch(false), b = patch(true);
    const auto right = b.side();
    const auto trace = PgTrace::make(a.side(), &right, nullptr, budget);
    REQUIRE(trace);
    const auto& d = trace->data();
    REQUIRE(d.pieces.size() == 3);
    REQUIRE(d.pieces[0].material.end == Q(1, 4));
    REQUIRE(d.pieces[1].material.end == Q(1, 2));
    const auto exact = trace->apply(d.reference, budget);
    REQUIRE(exact);
    for (const auto& v : exact->product)
        REQUIRE(v == PgTriple{});
    auto q = d.reference;
    q.values = coordinates(q.values.size());
    const auto y = trace->apply(q, budget);
    REQUIRE(y);
    REQUIRE(y->residual == y->product);
    const std::span<const PgTriple> state = q.values;
    for (std::size_t i = 0; i < d.pieces.size(); ++i) {
        const auto& interval = d.pieces[i].material;
        const Q u(2, 7), x = interval.begin + u * (interval.end - interval.begin);
        for (const auto& z : std::array<Q, 3>{-Q(1, 3), 0, Q(1, 4)}) {
            auto jump = sample(a, x, z, state.first(d.left_columns));
            plus(jump, sample(b, x, z, state.subspan(d.left_columns)), -1);
            REQUIRE(evaluate(d, *y, i, u, z) == jump);
        }
    }
    work_identity(*trace, q, *y);
}

template <class T>
void rejects(const T& result, Code expected) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == expected);
}
template <class T>
const T& checked(const std::optional<T>& x) {
    if (!x)
        throw std::logic_error("missing overlap data");
    return *x;
}
TEST_CASE("PG physical overlap clips a layer inside an atomic interval", "[pg][SH-D05][SH-D06]") {
    const auto a = patch(false), b = patch(true);
    const auto right = b.side(22);
    const auto trace = PgTrace::make(a.side(), &right, nullptr, budget);
    REQUIRE(trace);
    const auto& d = trace->data();
    REQUIRE(d.pieces.size() == 3);
    const auto& p = d.pieces;
    // 3(1+y)/8 < 1/2 requires y < 1/3. Only the second piece is cut.
    REQUIRE(p[0].overlap);
    REQUIRE(checked(p[0].overlap).end == Q(1, 4));
    REQUIRE(p[1].overlap);
    REQUIRE(checked(p[1].overlap).begin == Q(1, 4));
    REQUIRE(checked(p[1].overlap).end == Q(1, 3));
    REQUIRE(p[1].right);
    REQUIRE(checked(p[1].right).lower[0] == Q(15, 32));
    REQUIRE(checked(p[1].right).lower[1] == Q(9, 16));
    REQUIRE_FALSE(p[2].overlap);
    for (const auto& row : d.original)
        REQUIRE(row.piece < 2);
    rejects(PgTrace::make(a.side(21), &right, nullptr, budget), Code::GeometryInvalid);
}
TEST_CASE("PG fixed edge retains prescribed position and dual work", "[pg][SH-D05][SH-D06]") {
    const auto a = patch(false);
    const auto trace = PgTrace::make(a.side(), nullptr, nullptr, budget);
    REQUIRE(trace);
    const auto& d = trace->data();
    REQUIRE(d.normalized.size() < d.original.size());
    auto q = d.reference;
    const auto fixed = trace->apply(q, budget);
    REQUIRE(fixed);
    for (const auto& r : fixed->residual)
        REQUIRE(r == PgTriple{});
    q.values = coordinates(q.values.size());
    const auto moved = PgTrace::make(a.side(), nullptr, &q, budget);
    REQUIRE(moved);
    const auto y = moved->apply(q, budget);
    REQUIRE(y);
    const auto change = trace->apply(q, budget);
    REQUIRE(change);
    REQUIRE(change->product == y->product);
    for (std::size_t j = 0; j < y->product.size(); ++j) {
        REQUIRE(y->residual[j] == PgTriple{});
        for (unsigned c = 0; c < 3; ++c)
            REQUIRE(change->residual[j][c] == y->product[j][c] - fixed->product[j][c]);
    }
    REQUIRE(evaluate(d, *y, 1, Q(1, 2), Q(1, 5)) == sample(a, Q(3, 4), Q(1, 5), q.values));
    work_identity(*moved, q, *y);
    q.left[0] ^= 1;
    rejects(trace->apply(q, budget), Code::StaleGeneration);
    rejects(PgTrace::make(a.side(), nullptr, &q, budget), Code::StaleGeneration);
    q.left = d.reference.left;
    q.values.pop_back();
    rejects(trace->apply(q, budget), Code::InvalidInput);
    rejects(trace->transpose({}, budget), Code::InvalidInput);
    rejects(trace->restore({}, budget), Code::InvalidInput);
}
TEST_CASE("PG smooth side accepts parallel normal numerators of unequal length",
          "[pg][SH-D05][SH-D06]") {
    const auto a = patch(false);
    auto b = patch(true, {{{1, 0}, -Q(4, 3)}});
    b.frame.rotation = {{{Q(3, 5), 0, -Q(4, 5)}, {0, 1, 0}, {Q(4, 5), 0, Q(3, 5)}}};
    const auto right = b.side();
    REQUIRE(PgTrace::make(a.side(), &right, nullptr, budget));
    const auto c = patch(false, {{{1, 1}, Q(1, 8)}, {{0, 1}, -Q(1, 8)}});
    const auto e = patch(true, {{{1, 1}, Q(1, 4)}});
    const auto curved = e.side();
    const auto trace = PgTrace::make(c.side(), &curved, nullptr, budget);
    REQUIRE(trace);
    // The first normal component is -y/8 and vanishes at the left endpoint.
    bool has_director = false;
    for (const auto& row : trace->data().original) {
        if (row.piece == 0 && row.field == PgField::P) {
            REQUIRE(row.degree >= 3);
            has_director = true;
        }
    }
    REQUIRE(has_director);
}
TEST_CASE("PG joints reject inconsistent orientation and disconnected geometry",
          "[pg][SH-D05][SH-D06]") {
    const auto a = patch(false);
    auto b = patch(true);
    const auto fail = [&](const PgTraceSide& side) {
        rejects(PgTrace::make(a.side(), &side, nullptr, budget), Code::GeometryInvalid);
    };
    fail(a.side());
    b.frame.origin[2] = Q(1, 1000);
    fail(b.side());
    b.frame.origin[2] = 0;
    b.frame.rotation[0][0] = -1;
    b.frame.rotation[2][2] = -1;
    fail(b.side());
    b.frame.rotation[0][0] = 1;
    b.frame.rotation[2][2] = 1;
    b.segments[1].from = Q(1, 3);
    fail(b.side());
    const auto slope = patch(true, {{{1, 0}, Q(1, 8)}});
    fail(slope.side());
    // The height vanishes at every common breakpoint but not in the interior.
    const auto gap = patch(
        true,
        {{{0, 4}, Q(1, 128)}, {{0, 3}, -Q(7, 1024)}, {{0, 2}, Q(7, 4096)}, {{0, 1}, -Q(1, 8192)}});
    fail(gap.side());
    rejects(PgTrace::make(a.side(100), nullptr, nullptr, budget), Code::InvalidInput);
}
TEST_CASE("PG trace rejects exhausted budgets and cancellation before reuse",
          "[pg][SH-D05][SH-D06]") {
    const auto a = patch(false);
    const auto trace = PgTrace::make(a.side(), nullptr, nullptr, budget);
    REQUIRE(trace);
    const auto& d = trace->data();
    auto exact = budget;
    exact.rows = d.original.size();
    exact.nonzeros = d.nonzeros;
    exact.actions = d.actions;
    REQUIRE(PgTrace::make(a.side(), nullptr, nullptr, exact));
    for (auto field : {&PgTraceLimits::rows, &PgTraceLimits::nonzeros, &PgTraceLimits::actions,
                       &PgTraceLimits::bytes, &PgTraceLimits::integer_bits}) {
        auto limits = exact;
        limits.*field = (field == &PgTraceLimits::bytes || field == &PgTraceLimits::integer_bits)
                            ? 0
                            : limits.*field - 1;
        rejects(PgTrace::make(a.side(), nullptr, nullptr, limits), Code::ResourceExceeded);
    }
    std::stop_source cancel; // NOLINT(misc-const-correctness) request_stop is non-const on MSVC.
    cancel.request_stop();
    const auto token = cancel.get_token();
    rejects(PgTrace::make(a.side(), nullptr, nullptr, budget, token), Code::Cancelled);
    rejects(trace->apply(d.reference, budget, token), Code::Cancelled);
    rejects(trace->transpose({}, budget, token), Code::Cancelled);
    rejects(trace->restore({}, budget, token), Code::Cancelled);
    auto zero = budget;
    zero.bytes = 0;
    rejects(trace->apply(d.reference, zero), Code::ResourceExceeded);
    rejects(trace->transpose(coordinates(d.original.size()), zero), Code::ResourceExceeded);
    rejects(trace->restore(coordinates(d.normalized.size()), zero), Code::ResourceExceeded);
    REQUIRE(trace->apply(d.reference, budget));
}
} // namespace
