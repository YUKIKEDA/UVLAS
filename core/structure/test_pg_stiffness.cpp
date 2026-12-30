#include "structure/pg_stiffness.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <chrono>
#include <cstdlib>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
using Clock = std::chrono::steady_clock;
double seconds(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}
TEST_CASE("PG finite bending Hessian matches independent original residual and arbitrary tangent",
          "[pg][SH-D04][SH-D05][N4-04]") {
    const auto p = make_plate(Q(1, 64));
    auto trial = p.trial();
    trial.material.poisson = Scalar(1) / 4;
    const auto id = p.chart.data().id;
    const auto start = Clock::now();
    const auto prepared = take(PlateStiffness::prepare(trial, 256, plan));
    const auto preparation_seconds = seconds(start);
    auto x = p.reference;
    p.mode(x, 3, 0, Q(1, 16));
    p.mode(x, 19, 2, Q(1, 16));
    p.mode(x, 0, 0, Q(1, 32));
    const auto r = p.free(x);
    const auto begin = Clock::now();
    auto budget = cap;
    budget.integer_bits = 4096;
    budget.bytes = 1'000'000'000;
    const auto matrix = take(prepared.assemble({id, r}, budget));
    const auto assembly_seconds = seconds(begin);
    REQUIRE(matrix.order == 3 * r.size());
    REQUIRE(matrix.tangent_error < Q(1, 1'000'000'000'000LL));
    REQUIRE(matrix.force_error < Q(1, 1'000'000'000'000LL));
    PgValues v(r.size());
    int norm = 0;
    for (unsigned i = 0; i < matrix.order; ++i) {
        const int value = static_cast<int>((i * 7 + 5) % 29) - 14;
        norm += std::abs(value);
        v[i / 3][i % 3] = value;
    }
    const auto t = Clock::now();
    const auto a = take(plate_action(trial, {id, r}, {id, v}, {}, plan));
    const auto action_seconds = seconds(t);
    CAPTURE(preparation_seconds, assembly_seconds, action_seconds, matrix.order, matrix.bytes,
            matrix.actions);
    REQUIRE(a.position == x);
    REQUIRE(abs(matrix.energy - a.energy) <= matrix.energy_error);
    REQUIRE(matrix.energy > matrix.energy_error);
    const auto& force = a.residual.dual.free_force;
    const auto& tangent = a.linearized.dual.free_force;
    for (unsigned i = 0; i < matrix.order; ++i) {
        REQUIRE(abs(matrix.scale * matrix.force[i] - force[i / 3][i % 3]) <= matrix.force_error);
        PlateInteger value = 0;
        for (unsigned j = 0; j < matrix.order; ++j) {
            const unsigned h = std::max(i, j);
            value +=
                matrix.tangent.at(h * (h + 1) / 2 + std::min(i, j)) * numerator(v[j / 3][j % 3]);
        }
        REQUIRE(abs(value * matrix.scale - tangent[i / 3][i % 3]) <= norm * matrix.tangent_error);
    }
}

template <class T>
void rejects(const T& result, Code expected) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == expected);
}
TEST_CASE("PG assembly reuses prepared gradients for full state perturbations",
          "[pg][SH-D04][SH-D05][N4-04]") {
    const auto p = make_plate(Q(1, 8));
    const auto prepared = take(PlateStiffness::prepare(p.trial(), 192, plan));
    const auto id = p.chart.data().id;
    auto x = p.reference;
    p.mode(x, 0, 0, Q(1, 5));
    const auto free = p.free(x);
    const auto center = take(prepared.assemble({id, free}, cap));
    // The exact force along any line is cubic. A four-point derivative
    // eliminates the cubic term even for a finite step.
    const Q h(1, PlateInteger(1) << 56);
    const auto shifted = [&](int distance) {
        auto q = free;
        for (auto& triple : q)
            for (auto& v : triple)
                v += h * distance;
        return take(prepared.assemble({id, q}, cap));
    };
    const auto lm = shifted(-2), l = shifted(-1), r = shifted(1), rm = shifted(2);
    const Q radius =
        (lm.force_error + rm.force_error + 8 * (r.force_error + l.force_error)) / (12 * h) +
        center.order * center.tangent_error;
    REQUIRE(radius < Q(1, 1'000'000));
    REQUIRE(lm.scale == center.scale);
    for (unsigned i = 0; i < center.order; ++i) {
        const Q derivative =
            center.scale * (8 * (r.force[i] - l.force[i]) + lm.force[i] - rm.force[i]) / (12 * h);
        PlateInteger sum = 0;
        for (unsigned j = 0; j < center.order; ++j) {
            const auto k = std::max(i, j);
            sum += center.tangent[k * (k + 1) / 2 + std::min(i, j)];
        }
        REQUIRE(abs(derivative - center.scale * sum) <= radius);
    }
    const auto stale = p.chart.equations().data().id;
    rejects(prepared.assemble({stale, free}, cap), Code::StaleGeneration);
    auto inverted = p.reference;
    p.mode(inverted, 0, 0, -2);
    const auto reflected = p.free(inverted);
    rejects(prepared.assemble({id, reflected}, cap), Code::GeometryInvalid);
    auto low = cap;
    low.actions = center.actions - 1;
    rejects(prepared.assemble({id, free}, low), Code::ResourceExceeded);
    low = cap;
    low.nonzeros = center.tangent.size() - 1;
    rejects(prepared.assemble({id, free}, low), Code::ResourceExceeded);
    low = cap;
    low.bytes = center.bytes;
    low.actions = center.actions;
    const auto at_limit = take(prepared.assemble({id, free}, low));
    REQUIRE(at_limit.tangent == center.tangent);
    REQUIRE(at_limit.force == center.force);
    REQUIRE(at_limit.energy == center.energy);
    REQUIRE(at_limit.bytes == center.bytes);
    REQUIRE(at_limit.actions == center.actions);
    --low.bytes;
    rejects(prepared.assemble({id, free}, low), Code::ResourceExceeded);
    rejects(PlateStiffness::prepare(p.trial(), 1536, plan), Code::ResourceExceeded);
    std::stop_source cancel; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    cancel.request_stop();
    rejects(prepared.assemble({id, free}, cap, cancel.get_token()), Code::Cancelled);
    rejects(PlateStiffness::prepare(p.trial(), 192, plan, cancel.get_token()), Code::Cancelled);
    const auto retry = take(prepared.assemble({id, free}, cap));
    REQUIRE(retry.tangent == center.tangent);
    REQUIRE(retry.force == center.force);
    REQUIRE(retry.energy == center.energy);
}
} // namespace
