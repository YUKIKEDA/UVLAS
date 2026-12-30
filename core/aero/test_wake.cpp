#include "aero/test_wake_support.hpp"
#include "aero/wake_history.hpp"

#include <boost/hash2/sha2.hpp>

#include <bit>
namespace {
using namespace uvlas::aero::wake_test;
constexpr WakeHistoryLimits history_cap{1000000, budget};
WakeBytes save_block(const WakeGrowth& w) {
    auto result = save_wake_history(w, {42}, history_cap);
    REQUIRE(result);
    return std::move(*result);
}
TEST_CASE("Inherited signed strengths stay attached to their material rows",
          "[aero][IO4-06][UW-D03][J1-D03]") {
    Frame a(0, true), b(1, true);
    const auto empty = value(WakeGrowth::start(model(), a.input(), budget));
    std::vector<MaterialPosition> old;
    for (const auto& n : empty->front()) {
        auto point = n.position;
        point[0].hi += 1;
        old.push_back({{n.id.point, {0}}, point});
    }
    const PrescribedSheet sheet{1, xyz(1, 0, 0)};
    REQUIRE_FALSE(
        WakeGrowth::start_prescribed(model(Transport::Free), a.input(), sheet, old, budget));
    REQUIRE_FALSE(
        WakeGrowth::start_prescribed(model(), a.input(), {0, sheet.velocity}, old, budget));
    old.front().id.epoch.value = 1;
    REQUIRE_FALSE(WakeGrowth::start_prescribed(model(), a.input(), sheet, old, budget));
    old.front().id.epoch.value = 0;
    auto seed = value(WakeGrowth::start_prescribed(model(), a.input(), sheet, old, budget));
    auto restored =
        value(restore_wake_history({model(), {0}, {42}}, a.bound, save_block(*seed), history_cap));
    auto proposal1 = old;
    for (auto& node : proposal1)
        node.position[0].hi += 1;
    for (auto node : old) {
        node.id.epoch.value = 1;
        proposal1.push_back(node);
    }
    auto first = value(restored->trial(b.input(), proposal1, budget));
    REQUIRE(first->transport_converged());
    REQUIRE(first->bands().size() == 12);
    for (Ord i = 0; i < 12; ++i) {
        const auto& band = first->bands()[i];
        const auto edge = i % 4;
        const auto wing = edge / 2;
        REQUIRE(band.epoch.value == i / 4);
        REQUIRE(band.mu.hi == (wing ? -1. : 1.) * strength(i / 4 == 2 ? 1 : 0, wing, edge % 2));
    }
    auto bytes = save_block(*first);
    REQUIRE(save_block(*value(
                restore_wake_history({model(), {1}, {42}}, b.bound, bytes, history_cap))) == bytes);
    // A seeded sheet predates physical time zero. Its age window is the
    // material count, not the accepted step count. Retiring one row keeps
    // the signed traces of both wings at their actual release epochs.
    Frame c(2, true);
    auto kept = old;
    for (auto& node : kept) {
        ++node.id.epoch.value;
        node.position[0].hi += 1;
    }
    for (const auto& node : first->front()) {
        auto position = node.position;
        position[0].hi += 1;
        kept.push_back({{node.id.point, first->material_epoch()}, position});
    }
    REQUIRE_FALSE(first->trial(c.input(), kept, budget, {}, FixedAge{1}));
    const auto next = value(first->trial(c.input(), kept, budget, {}, FixedAge{2}));
    REQUIRE(next->epoch().value == 2);
    REQUIRE(next->material_epoch().value == 3);
    REQUIRE(next->transport_converged());
    REQUIRE(next->bands().size() == 12);
    for (Ord i = 0; i < 12; ++i) {
        const auto& band = next->bands()[i];
        const auto edge = i % 4;
        const auto wing = edge / 2;
        REQUIRE(band.epoch.value == 1 + i / 4);
        REQUIRE(band.mu.hi == (wing ? -1. : 1.) * strength(i / 4, wing, edge % 2));
    }
    REQUIRE(save_block(*first) == bytes);
    auto strict = budget;
    strict.transport = TransportAllowance{{0, 0, 0}, {1, 1, 1}};
    REQUIRE(value(restored->trial(b.input(), proposal1, strict))->transport_converged());
    for (auto i : {std::size_t{0}, old.size()}) {
        auto changed = proposal1;
        changed[i].position[1].lo = 0x1p-48;
        REQUIRE(value(restored->trial(b.input(), changed, budget))->transport_converged());
        REQUIRE_FALSE(value(restored->trial(b.input(), changed, strict))->transport_converged());
        strict.transport->trapezoid[1] = 0x1p-48;
        REQUIRE(value(restored->trial(b.input(), changed, strict))->transport_converged());
        strict.transport->trapezoid[1] = 0;
    }
    proposal1[0].position[0].hi += .125;
    REQUIRE_FALSE(value(restored->trial(b.input(), proposal1, budget))->transport_converged());
}
TEST_CASE("Mature material uses the selected velocity axis with an independent host ceiling",
          "[aero][UW-D03][UW-D04][J1-D03]") {
    Frame a(0, true), b(1, true), c(2, true);
    auto zero = value(WakeGrowth::start(model(), a.input(), budget));
    auto first = value(zero->trial(b.input(), proposal(1), budget));
    auto changed = proposal(2);
    REQUIRE(changed.back().id.epoch.value == 0);
    changed.back().position[2].lo = 0x1p-48;
    auto cfg = budget;
    cfg.transport = TransportAllowance{{0, 0, 0}, {1, 1, 0}};
    REQUIRE_FALSE(value(first->trial(c.input(), changed, cfg))->transport_converged());
    // At h = 1 the BDF2 coefficient of the endpoint is 3/2.
    cfg.transport->bdf2[2] = 3 * 0x1p-49;
    REQUIRE(value(first->trial(c.input(), changed, cfg))->transport_converged());
    cfg.history_tolerance = 0x1p-48;
    REQUIRE_FALSE(value(first->trial(c.input(), changed, cfg))->transport_converged());
    cfg.transport->bdf2[0] = -1;
    REQUIRE_FALSE(first->trial(c.input(), changed, cfg));
}
TEST_CASE("Restored wake continues the birth and BDF2 stencils without its original owner",
          "[aero][IO4-06][UW-D03][UW-D04][J1-D08]") {
    Frame a(0, true), b(1, true), c(2, true);
    b.gamma[0].gamma.lo = 0x1p-69;
    auto zero = value(WakeGrowth::start(model(), a.input(), budget));
    auto one = value(zero->trial(b.input(), proposal(1), budget));
    auto two = value(one->trial(c.input(), proposal(2), budget));
    auto initial =
        value(restore_wake_history({model(), {0}, {42}}, a.bound, save_block(*zero), history_cap));
    const auto bytes = save_block(*one);
    REQUIRE(save_block(*value(initial->trial(b.input(), proposal(1), budget))) == bytes);
    zero.reset();
    one.reset();
    auto resumed = value(restore_wake_history({model(), {1}, {42}}, b.bound, bytes, history_cap));
    auto replay = value(resumed->trial(c.input(), proposal(2), budget));
    REQUIRE(replay->prior_circulation()[0].gamma.lo == 0x1p-69);
    REQUIRE(replay->bands()[7].mu.lo == -0x1p-69);
    auto saved = save_block(*two);
    REQUIRE(save_block(*replay) == saved);
    const WakeHistoryKey key{model(), {2}, {42}};
    auto exact = history_cap;
    exact.bytes = saved.size();
    auto restored = value(restore_wake_history(key, c.bound, saved, exact));
    saved.clear();
    REQUIRE(save_block(*restored) == save_block(*two));
    REQUIRE(save_wake_history(*restored, {42}, exact));
    --exact.bytes;
    const auto short_save = save_wake_history(*two, {42}, exact);
    REQUIRE_FALSE(short_save);
    REQUIRE(short_save.error().code == Code::ResourceExceeded);
    const auto block = save_block(*two);
    auto failure = [&](WakeHistoryKey k, WakeHistoryLimits restore_limits, Code code,
                       std::stop_token token = {}) {
        const auto r = restore_wake_history(k, c.bound, block, restore_limits, token);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == code);
    };
    failure(key, exact, Code::ResourceExceeded);
    exact = history_cap;
    exact.growth.material_points = 11;
    failure(key, exact, Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    failure(key, history_cap, Code::Cancelled, cancel.get_token());
    const auto cancelled = save_wake_history(*two, {42}, history_cap, cancel.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    for (auto field : {&GrowthModel::step, &GrowthModel::radius}) {
        auto altered = key;
        (altered.model.*field).lo = 0x1p-70;
        failure(altered, history_cap, Code::CheckpointIncompatible);
    }
    failure({model(Transport::Free), {2}, {42}}, history_cap, Code::CheckpointIncompatible);
    failure({model(), {1}, {42}}, history_cap, Code::StaleGeneration);
    failure({model(), {2}, {43}}, history_cap, Code::StaleGeneration);
    auto other = model();
    ++other.id.value;
    failure({other, {2}, {42}}, history_cap, Code::StaleGeneration);
    other = model();
    ++other.input_revision;
    failure({other, {2}, {42}}, history_cap, Code::StaleGeneration);
    REQUIRE_FALSE(restore_wake_history(key, Frame(2).bound, block, history_cap));
    REQUIRE_FALSE(restore_wake_history(key, b.bound, block, history_cap));
    REQUIRE_FALSE(restore_wake_history(key, {}, block, history_cap));
    REQUIRE(save_block(*value(resumed->trial(c.input(), proposal(2), budget))) == block);
}
TEST_CASE("Freshly checksummed records must still satisfy physical wake identity and transport",
          "[aero][IO4-06][UW-D03][UW-D04][J1-D08]") {
    Frame a(0, true), b(1, true), c(2, true);
    auto zero = value(WakeGrowth::start(model(), a.input(), budget));
    auto one = value(zero->trial(b.input(), proposal(1), budget));
    auto two = value(one->trial(c.input(), proposal(2), budget));
    auto data = save_block(*two);
    const WakeHistoryKey key{model(), {2}, {42}};
    auto reject = [&](WakeBytes copy, bool reseal = true) {
        if (reseal) {
            boost::hash2::sha2_256 hash;
            hash.update(copy.data(), copy.size());
            const auto tag = hash.result();
            copy.insert(copy.end(), tag.begin(), tag.end());
        }
        auto result = restore_wake_history(key, c.bound, copy, history_cap);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::CheckpointCorrupt);
    };
    data.back() ^= 1;
    reject(data, false);
    data.resize(data.size() - 32);
    // Independent offsets in the two-wing record: 4 current and 4
    // prior columns, 12 bands, 6 mature rows and 6 birth rows.
    constexpr Ord gamma = 136, prior = gamma + 4 * 24 + 8, band = prior + 4 * 24 + 8,
                  row = band + 12 * 32 + 8, birth = row + 6 * 176, vel = birth + 6 * 128 + 8;
    REQUIRE(data.size() > vel + 6 * 96);
    for (auto i : {gamma, prior + 16, band, band + 8, band + 4 * 32 + 24, band + 8 * 32 + 16, row,
                   row + 8, row + 16, row + 30, row + 78, row + 120, row + 134, birth + 120,
                   vel + 31, vel + 6 * 96 + 8, data.size() - 1}) {
        CAPTURE(i);
        auto copy = data;
        copy.at(i) ^= 1;
        reject(std::move(copy));
    }
    auto missing = data;
    missing.erase(missing.begin() + row, missing.begin() + row + 176);
    reject(std::move(missing));
    data.push_back(0);
    reject(std::move(data));
}

void identical(const P1Enclosure& a, const P1Enclosure& b) {
    using U = std::uint64_t;
    REQUIRE(std::bit_cast<U>(a.center.hi) == std::bit_cast<U>(b.center.hi));
    REQUIRE(std::bit_cast<U>(a.center.lo) == std::bit_cast<U>(b.center.lo));
    REQUIRE(std::bit_cast<U>(a.radius) == std::bit_cast<U>(b.radius));
    REQUIRE(a.exponent == b.exponent);
}

TEST_CASE("Material rows release once from a shared TE and keep signed P1 traces",
          "[aero][UW-D03][UW-D04][UW-D08][J1-D01]") {
    Frame a(0, true), b(1, true), c(2, true);
    auto zero = value(WakeGrowth::start(model(), a.input(), budget));
    auto one = value(zero->trial(b.input(), proposal(1), budget));
    auto two = value(one->trial(c.input(), proposal(2), budget));
    REQUIRE(zero->rows().empty());
    REQUIRE(one->rows().size() == 6);
    REQUIRE(two->rows().size() == 12);
    REQUIRE(two->front().size() == 6);
    REQUIRE(two->bands().size() == 12);
    REQUIRE(two->traces().size() == 12);
    REQUIRE(one->transport_converged());
    REQUIRE(two->transport_converged());
    std::map<StrengthId, double> values;
    for (const auto& s : two->strengths())
        values.emplace(s.id, s.value.real.hi);
    std::map<FaceId, SignedStrength> gamma;
    std::vector<WakeColumns> strips;
    for (const auto& trace : two->traces()) {
        if (const auto* f = std::get_if<BoundColumn>(&trace.columns))
            gamma.emplace(trace.face, f->column);
        else
            strips.push_back(std::get<WakeColumns>(trace.columns));
    }
    REQUIRE(strips.size() == 8);
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u}) {
            const auto k = 2 * w + j;
            const auto bound_column = gamma.at({10 * w + j});
            REQUIRE(strips[4 + k].left.id == bound_column.id);
            REQUIRE(strips[4 + k].left.sign == (w ? -1 : 1));
            REQUIRE(strips[4 + k].right == strips[k].left);
            REQUIRE(strips[k].left.id != strips[k].right.id);
            REQUIRE(strips[k].left.sign * values.at(strips[k].left.id) ==
                    (w ? -1. : 1.) * strength(1, w, j));
            REQUIRE(strips[k].right.sign * values.at(strips[k].right.id) ==
                    (w ? -1. : 1.) * strength(0, w, j));
        }
    for (Ord e = 0; e < 3; ++e)
        for (Ord w : {0u, 1u}) {
            for (Ord j : {0u, 1u}) {
                const auto& band = two->bands()[4 * e + 2 * w + j];
                REQUIRE(band.epoch.value == e);
                REQUIRE(band.trailing == a.bound->topology().trailing()[2 * w + j].wake_source.id);
                REQUIRE(band.mu.hi == (w ? -1. : 1.) * strength(e, w, j));
            }
            for (Ord j : {0u, 1u, 2u}) {
                if (e == 2) {
                    const auto& front = two->front()[3 * w + j];
                    REQUIRE(front.id.point == node(w, 1, j));
                    REQUIRE(front.position[2].hi == grid(2, w, 1, j)[2].hi);
                    continue;
                }
                const auto& row = two->rows()[6 * e + 3 * w + j];
                REQUIRE(row.id == (Material{node(w, 1, j), {e}}));
                REQUIRE(row.vertex != row.id.point);
                REQUIRE(row.stencil == (e ? Stencil::Birth : Stencil::Bdf2));
                REQUIRE(row.previous.has_value() == (e == 0));
                for (Ord k = 0; k < 3; ++k) {
                    if (!e)
                        REQUIRE((*row.previous)[k].hi == grid(0, w, 1, j)[k].hi);
                    REQUIRE(row.position[k].hi == material(2, e, w, j)[k].hi);
                    REQUIRE(std::abs(center(row.residual[k])) < 1e-15);
                }
            }
        }
}
TEST_CASE("Retry reconstructs the step from the same immutable wake",
          "[aero][UW-D07][UW-D08][J1-D01]") {
    Frame a(0), b(1), c(2);
    auto scaled = model();
    scaled.step = {.25, 0};
    const auto input = [](const Frame& frame) {
        auto f = frame.input();
        for (auto& component : f.wind)
            component.hi *= 4.;
        return f;
    };
    auto zero = value(WakeGrowth::start(scaled, input(a), budget));
    auto one = value(zero->trial(input(b), proposal(1), budget));
    auto x = proposal(2);
    x.back().position[1].hi += .125;
    x.front().position[0].hi -= .125;
    const auto not_solved = value(one->trial(input(c), x, budget));
    REQUIRE_FALSE(not_solved->transport_converged());
    REQUIRE(std::abs(center(not_solved->rows().front().residual[1]) - .75) < 1e-15);
    REQUIRE(std::abs(center(not_solved->rows().back().residual[0]) + .125) < 1e-15);
    auto future = input(c);
    future.epoch = {3};
    const auto refused = not_solved->trial(future, {}, budget);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::NonlinearUnconverged);
    auto stale = input(c);
    stale.input_revision++;
    REQUIRE_FALSE(one->trial(stale, x, budget));
    REQUIRE_FALSE(one->trial(input(b), x, budget));
    auto cap = budget;
    cap.material_points = 11;
    auto over = one->trial(input(c), x, cap);
    REQUIRE_FALSE(over);
    REQUIRE(over.error().code == Code::ResourceExceeded);
    x[0].id = x[1].id;
    REQUIRE_FALSE(one->trial(input(c), x, budget));
    x = proposal(2);
    x[0].position = grid(2, 1, 1, 2);
    REQUIRE_FALSE(one->trial(input(c), x, budget));
    x = proposal(2);
    x.back().position = grid(2, 1, 1, 0);
    const auto touch = one->trial(input(c), x, budget);
    REQUIRE_FALSE(touch);
    REQUIRE(touch.error().code == Code::GeometryInvalid);
    x = proposal(2);
    std::stop_source source;
    source.request_stop();
    auto cancelled = one->trial(input(c), x, budget, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    auto retry = value(one->trial(input(c), x, budget));
    REQUIRE(retry->transport_converged());
    REQUIRE(one->epoch().value == 1);
    REQUIRE(one->rows().size() == 6);
    REQUIRE(retry->rows().front().id == one->rows().front().id);
    REQUIRE(retry->rows().back().id == not_solved->rows().back().id);
}
TEST_CASE("Free transport uses all bound and P1 sheets and parent TE fluid velocities",
          "[aero][UI-D02][UW-D03][UW-D04][J1-D01]") {
    Frame a(0), b(1);
    auto start = value(WakeGrowth::start(model(Transport::Free), a.input(), budget));
    auto trial = value(start->trial(b.input(), proposal(1), budget));
    REQUIRE_FALSE(trial->transport_converged());
    REQUIRE(trial->usage().contour_calls > 0);
    REQUIRE(trial->usage().analytic_calls > 0);
    REQUIRE(trial->rows().size() == 6);
    for (Ord w : {0u, 1u})
        for (Ord j : {0u, 1u, 2u}) {
            const auto i = 3 * w + j;
            const auto x = grid(0, w, 1, j), y = material(1, 0, w, j);
            const auto old = oracle(x, 0), now = oracle(y, 1), front = oracle(grid(1, w, 1, j), 1);
            const Vec residual = to_vec(y) - to_vec(x) - .5 * (old + now);
            for (Ord k = 0; k < 3; ++k) {
                const auto c = static_cast<int>(k);
                REQUIRE(std::abs(center(start->front()[i].velocity[k]) - old[c]) < 1e-10);
                REQUIRE(std::abs(center(trial->front()[i].velocity[k]) - front[c]) < 1e-10);
                REQUIRE(std::abs(center(trial->rows()[i].velocity[k]) - now[c]) < 1e-10);
                REQUIRE(std::abs(center(trial->rows()[i].residual[k]) - residual[c]) < 1e-10);
            }
        }
    auto low = budget;
    low.scatter.local.budget = P1Limits{trial->usage().reservation, Admission::Estimate};
    low.scatter.local.budget->capacity.steps--;
    auto refused = start->trial(b.input(), proposal(1), low);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::ResourceExceeded);
    REQUIRE(start->rows().empty());
}
// Solve the six first-step positions by a separate fixed-point
// integration, then exercise the second-step residual off solution.
TEST_CASE("Second free strip transports the original signed material history",
          "[aero][IO4-06][UW-D03][UW-D04][J1-D01]") {
    Frame a(0), b(1), c(2);
    auto start = value(WakeGrowth::start(model(Transport::Free), a.input(), budget));
    auto x = proposal(1);
    std::array<Vec, 6> base;
    for (Ord i = 0; i < x.size(); ++i) {
        auto p = grid(0, i / 3, 1, i % 3);
        base[i] = to_vec(p) + .5 * oracle(p, 0);
    }
    for (int iter = 0; iter < 20; ++iter) {
        auto y = x;
        double error = 0;
        for (Ord i = 0; i < x.size(); ++i) {
            const auto j = x.size() - 1 - i;
            const Vec p = to_vec(x[j].position);
            const Vec q = base[i] + .5 * field<24>(p, 1, x);
            error = std::max(error, (q - p).norm());
            y[j].position = xyz(q.x(), q.y(), q.z());
        }
        x = std::move(y);
        if (error < 1e-14)
            break;
    }
    const auto first = value(start->trial(b.input(), x, budget));
    REQUIRE(first->transport_converged());
    const auto second = value(first->trial(c.input(), proposal(2), budget));
    REQUIRE_FALSE(second->transport_converged());
    auto rejected = save_wake_history(*second, {42}, history_cap);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::NonlinearUnconverged);
    auto restored = value(restore_wake_history({model(Transport::Free), {1}, {42}}, b.bound,
                                               save_block(*first), history_cap));
    const auto replay = value(restored->trial(c.input(), proposal(2), budget));
    REQUIRE(replay->rows().size() == second->rows().size());
    for (Ord i = 0; i < second->rows().size(); ++i)
        for (Ord k = 0; k < 3; ++k) {
            identical(replay->rows()[i].velocity[k], second->rows()[i].velocity[k]);
            identical(replay->rows()[i].residual[k], second->rows()[i].residual[k]);
        }

    REQUIRE(second->rows().size() == 12);
    for (Ord i = 0; i < 6; ++i) {
        const Ord w = i / 3, j = i % 3;
        const auto old = x[5 - i].position;
        REQUIRE((to_vec(old) - base[i] - .5 * oracle(old, 1, x)).norm() < 1e-12);
        const auto attached = grid(1, w, 1, j), young = material(2, 1, w, j),
                   mature = material(2, 0, w, j);
        const Vec birth =
            to_vec(young) - to_vec(attached) - .5 * (oracle(attached, 1, x) + oracle(young, 2));
        const Vec history = .5 * (3 * to_vec(mature) - 4 * to_vec(old) + to_vec(grid(0, w, 1, j))) -
                            oracle(mature, 2);
        for (Ord k = 0; k < 3; ++k) {
            const auto axis = static_cast<int>(k);
            REQUIRE(std::abs(center(second->rows()[i].residual[k]) - history[axis]) < 1e-10);
            REQUIRE(std::abs(center(second->rows()[i + 6].residual[k]) - birth[axis]) < 1e-10);
        }
    }
}
} // namespace
