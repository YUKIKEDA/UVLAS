#include "coupled/advance_j1.hpp"
#include "coupled/test_j1_plate.hpp"

#include <chrono>
#include <limits>
#include <string_view>

namespace {
namespace flow = uvlas::aero::detail;
using uvlas::numeric::ExecutionBudget;
using uvlas::numeric::ExecutionRecord;
using uvlas::numeric::ResourceKind;
using Clock = ExecutionBudget::Clock;
constexpr std::uint64_t second_ns = 1'000'000'000;
using uvlas::aero::Material;
using uvlas::numeric::WordPair;
Q exact(WordPair x) {
    return Q(x.hi) + Q(x.lo);
}
const Plate& plate() {
    static const auto p = make_plate(Q(1, 8));
    return p;
}
constexpr flow::GrowthLimits growth{
    6,
    {100000, 100000},
    {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
const j1::ForceCaps caps{Q(1, 100'000'000), Q(1, 100'000'000)};
const j1::AdvanceLimits budget{
    {{plan,
      {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact},
      {growth, 4, 10000, 1e-12, 10., 1e-15},
      10.,
      caps,
      caps,
      PgTraceLimits{10000, 1000000, 4000000000ULL, 2000000000, 16384}},
     {1ULL << 24, 90, 100},
     1e-7,
     .25,
     4,
     6},
    4096,
    cap,
    Q(1, 1000)};
struct Example {
    const Plate& p = plate();
    PgTraceId id = p.chart.data().id;
    PgValues zero = PgValues(p.reference.size());
    j1::TransientModel m;
    j1::TransientParent::Owner initial;
    explicit Example(flow::Transport kind, bool moving = false)
        : m{{p.trial(), 3, Q(1, 2)},
            {conditions(0).key, 1, 1},
            {{conditions(0).key.model}, 42, {.5, 0}, {.5, 0}, kind},
            1.25} {
        auto velocity = zero;
        if (moving)
            p.mode(velocity, 0, 0, Q(1, 8));
        const auto r = p.free(p.reference), u = p.free(velocity);
        const std::array gamma{flow::BoundStrength{{0}, {}}};
        const std::array rates{flow::InitialRate{{0}, {}}};
        initial = take(j1::start_transient(
            m, {{{id, r}, {id, u}, {id, zero}}, {id, zero}, gamma, rates, xyz(0, -2, 0)},
            budget.solve.endpoint));
    }
    j1::AdvanceInput input(j1::TransientParent::Owner parent, Position wind) const {
        return {std::move(parent), {id, zero}, wind, {}};
    }
};
TEST_CASE("Zero Case allowance admits exact force and transport balance",
          "[J1-D01][J1-D02][UW-D03]") {
    const Example s(flow::Transport::Prescribed);
    auto strict = budget;
    strict.solve.endpoint.projection.reset();
    strict.solve.force_tolerance = 0;
    strict.solve.endpoint.flow.growth.transport.emplace();
    const auto first = take(j1::advance_transient(s.m, s.input(s.initial, xyz(0, -2, 0)), strict));
    REQUIRE(first.step.fractions.empty());
    REQUIRE(first.recovered.candidate->wake()->transport_converged());
}
TEST_CASE("Prescribed transport predicts births and old points on distinct stencils",
          "[J1-D01][J1-D02]") {
    const Example s(flow::Transport::Prescribed);
    // Compare against the exact zero-equilibrium oracle here. The free
    // gust case below exercises bounded projection of internal forces.
    auto exact_loads = budget;
    exact_loads.solve.endpoint.projection.reset();
    auto x = s.input(s.initial, xyz(0, -3, 0));
    const double tiny = std::ldexp(1., -64);
    x.wind[1].lo = tiny;
    const auto first = take(j1::advance_transient(s.m, x, exact_loads));
    REQUIRE(first.step.fractions.empty());
    const auto p = first.recovered.candidate;
    const auto rows = p->wake()->rows();
    REQUIRE(rows.size() == 2);
    for (const auto& row : rows)
        REQUIRE(exact(row.position[1]) - exact(row.parent[1]) == -Q(5, 4) + Q(tiny) / 4);
    const auto y = s.input(p, xyz(0, -1, 0));
    const auto guess = take(j1::predict_transient(s.m, y, exact_loads));
    REQUIRE(guess.positions.size() == 4);
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& old = guess.positions[i];
        const auto& birth = guess.positions[i + rows.size()];
        const auto& front = p->wake()->front()[i];
        REQUIRE(old.id == rows[i].id);
        const Material expected{front.id.point, {1}};
        REQUIRE(birth.id == expected);
        REQUIRE(abs(exact(old.position[1]) - exact(rows[i].parent[1]) + 2 - Q(tiny) / 3) < width);
        REQUIRE(exact(birth.position[1]) - exact(front.position[1]) == -1 + Q(tiny) / 4);
    }
    const auto second = take(j1::advance_transient(s.m, y, exact_loads));
    REQUIRE(second.step.fractions.empty());
    REQUIRE(second.step.endpoint.parent == p);
    REQUIRE(second.step.endpoint.candidate == second.recovered.candidate);
    REQUIRE(second.recovered.candidate->wake()->epoch().value == 2);
    REQUIRE(second.recovered.candidate->current().time == 1);
    REQUIRE(second.recovered.a_bal == s.zero);
    REQUIRE(second.recovered.support == s.zero);
    REQUIRE(p->wake()->epoch().value == 1);
    // Pure external support load. A retry may not inherit its sibling's
    // load, nor can a different endpoint force modify the retained result.
    auto supported = y;
    auto applied = s.zero;
    const auto pivot = s.p.chart.data().pivots.front().original;
    for (const auto& term : s.p.chart.equations().data().entries(pivot))
        applied[term.column][1] += term.weight;
    supported.load = {s.id, applied};
    const auto loaded = take(j1::advance_transient(s.m, supported, exact_loads));
    REQUIRE(loaded.recovered.total_force == applied);
    REQUIRE(loaded.recovered.a_bal == s.zero);
    REQUIRE(loaded.recovered.lambda_bal[pivot][1] == 1);
    REQUIRE(second.recovered.total_force == s.zero);
    auto short_budget = exact_loads;
    short_budget.solve.endpoint.flow.growth.material_points = 3;
    const auto refused = j1::advance_transient(s.m, y, short_budget);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::ResourceExceeded);
    short_budget = exact_loads;
    short_budget.max_unknowns = 1;
    const auto failed_recovery = j1::advance_transient(s.m, y, short_budget);
    REQUIRE_FALSE(failed_recovery);
    REQUIRE(failed_recovery.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = j1::advance_transient(s.m, y, exact_loads, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
TEST_CASE("Free coordinates use physical velocity on the independent columns", "[J1-D01][J1-D02]") {
    const Example s(flow::Transport::Free, true);
    const auto x = s.input(s.initial, xyz(0, -2, 0));
    const auto guess = take(j1::predict_transient(s.m, x, budget));
    auto expected = s.p.reference;
    s.p.mode(expected, 0, 0, Q(1, 16));
    REQUIRE(guess.position == s.p.free(expected));
    REQUIRE(guess.position != s.initial->current().position);
    auto wrong = s.m;
    wrong.plate.density *= 2;
    const auto stale = j1::predict_transient(wrong, x, budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    auto invalid = x;
    invalid.wind[0].lo = std::numeric_limits<double>::quiet_NaN();
    const auto nan = j1::predict_transient(s.m, invalid, budget);
    REQUIRE_FALSE(nan);
    REQUIRE(nan.error().code == Code::Nonfinite);
    invalid = x;
    invalid.parent.reset();
    REQUIRE_FALSE(j1::predict_transient(s.m, invalid, budget));
    auto tiny = budget;
    tiny.work.bytes = 1;
    const auto rejected = j1::predict_transient(s.m, x, tiny);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::ResourceExceeded);
}
TEST_CASE("Restored wall budgets include preparation before predicting an endpoint",
          "[J1-D08][N4-08][IO4-06]") {
    const Example s(flow::Transport::Prescribed);
    const auto x = s.input(s.initial, xyz(0, -2, 0));
    const ExecutionRecord saved{{10 * second_ns, 20}, {6 * second_ns, 18}};
    // Backdate the origin, never sleep. Case and host can separately be
    // the active limit; neither may reset time on restoration.
    for (const auto host : {3 * second_ns, 8 * second_ns}) {
        auto clock = take(ExecutionBudget::start(Clock::now() - std::chrono::seconds(5),
                                                 {12 * second_ns, 30}, saved, host));
        auto expired = j1::advance_transient(s.m, x, budget, {}, &clock);
        REQUIRE_FALSE(expired);
        REQUIRE(expired.error().code == Code::ResourceExceeded);
        REQUIRE(expired.error().resource);
        REQUIRE(expired.error().resource->kind == ResourceKind::Nanoseconds);
        REQUIRE(expired.error().resource->required == std::min(host, 4 * second_ns));
        REQUIRE(expired.error().resource->observed >= 5 * second_ns);
        // A rejected deadline must not even inspect invalid trial data.
        const auto before_prediction = j1::advance_transient(s.m, {}, budget, {}, &clock);
        REQUIRE_FALSE(before_prediction);
        REQUIRE(before_prediction.error().resource);
        REQUIRE(before_prediction.error().resource->kind == ResourceKind::Nanoseconds);
        const auto before_solve = j1::solve_transient(s.m, {}, budget.solve, {}, &clock);
        REQUIRE_FALSE(before_solve);
        REQUIRE(before_solve.error().resource);
        REQUIRE(before_solve.error().resource->kind == ResourceKind::Nanoseconds);
        std::stop_source stop;
        stop.request_stop();
        auto cancelled = j1::advance_transient(s.m, x, budget, stop.get_token(), &clock);
        REQUIRE_FALSE(cancelled);
        REQUIRE(cancelled.error().code == Code::Cancelled);
    }
    REQUIRE(s.initial->wake()->epoch().value == 0);
    REQUIRE(s.initial->wake()->rows().empty());
    // Exactly exhausted iteration budgets allow a converged predictor.
    auto none = take(ExecutionBudget::start(Clock::now(), {3600 * second_ns, 0}));
    const auto balanced = take(j1::advance_transient(s.m, x, budget, {}, &none));
    REQUIRE(balanced.step.fractions.empty());
    REQUIRE(take(none.inspect({})).spent.iterations == 0);
}
TEST_CASE("Free transport retries after the linear budget runs out",
          "[J1-D01][J1-D02][J1-D08][IO4-06]") {
    const Example s(flow::Transport::Free);
    auto limits_step = budget;
    limits_step.solve.endpoint.projection.reset();
    const ExecutionRecord previous{{3600 * second_ns, 20}, {6 * second_ns, 18}};
    auto running = take(ExecutionBudget::start(Clock::now(), previous.limit, previous));
    const auto first = take(
        j1::advance_transient(s.m, s.input(s.initial, xyz(0, -2, 0)), limits_step, {}, &running));
    const auto checkpoint = take(running.inspect({}));
    REQUIRE(checkpoint.spent.iterations == 18);
    REQUIRE(checkpoint.spent.nanoseconds >= previous.spent.nanoseconds);
    constexpr j1::ParentHistoryLimits blocks{{10'000'000, cap, cap}, 1'000'000};
    const auto& endpoint = limits_step.solve.endpoint;
    const auto archive =
        take(j1::save_transient_parent(s.m, first.step.endpoint, endpoint, blocks));
    const auto origin = Clock::now() - std::chrono::seconds(1);
    auto resumed = take(ExecutionBudget::start(origin, {7200 * second_ns, 30}, checkpoint));
    const auto p = take(j1::restore_transient_parent(s.m, first.recovered.candidate->grid().key,
                                                     {1}, archive, endpoint, blocks));
    REQUIRE(p != first.recovered.candidate);
    REQUIRE(p->current().time == first.recovered.candidate->current().time);
    const auto saved = first.recovered.total_force;
    const auto position = p->current().position;
    const auto y = s.input(p, xyz(0, -2.25, 0));
    auto limited = limits_step;
    limited.solve.linear.actions = 1;
    const auto failed = j1::advance_transient(s.m, y, limited, {}, &resumed);
    REQUIRE_FALSE(failed);
    REQUIRE(take(resumed.inspect({})).spent.iterations == 19);
    REQUIRE(failed.error().code == Code::ResourceExceeded);
    REQUIRE(std::string_view(failed.error().operation.data()) == "gmres.actions");
    REQUIRE(p->current().position == position);
    REQUIRE(p->wake()->epoch().value == 1);
    REQUIRE(p->wake()->rows().size() == 2);
    REQUIRE(first.recovered.total_force == saved);
    const auto second = take(j1::advance_transient(s.m, y, limits_step, {}, &resumed));
    const auto boundary = Clock::now();
    const auto record = take(resumed.inspect({}, boundary));
    REQUIRE(record.limit.iterations == 20);
    REQUIRE(record.limit.nanoseconds == previous.limit.nanoseconds);
    REQUIRE(record.spent.iterations == 20);
    REQUIRE(
        record.spent.nanoseconds ==
        checkpoint.spent.nanoseconds +
            static_cast<std::uint64_t>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(boundary - origin).count()));
    REQUIRE(second.step.fractions.size() == 1);
    REQUIRE(second.step.endpoint.parent == p);
    REQUIRE(second.step.products > 1);
    REQUIRE_FALSE(second.step.fractions.empty());
    const auto q = second.recovered.candidate;
    REQUIRE(q->wake()->epoch().value == 2);
    REQUIRE(q->wake()->rows().size() == 4);
    REQUIRE(q->wake()->transport_converged());
    for (const auto& row : q->wake()->rows()) {
        const auto dy = exact(row.position[1]) - exact(row.parent[1]);
        // Birth trapezoid and old-row BDF2 with previous increment -1.
        const Q expected = row.id.epoch.value == 1 ? -Q(17, 16) : -Q(13, 12);
        REQUIRE(abs(dy - expected) < Q(1, 1000000000000LL));
    }
    REQUIRE(first.recovered.total_force == saved);
    // Another restart cannot reinstate the larger Case limit. A
    // different driving velocity would require a 21st outer iteration.
    auto exhausted = take(ExecutionBudget::start(Clock::now(), {7200 * second_ns, 30}, record));
    const auto old_position = q->current().position;
    const auto old_force = second.recovered.total_force;
    const auto blocked =
        j1::advance_transient(s.m, s.input(q, xyz(0, -2, 0)), limits_step, {}, &exhausted);
    REQUIRE_FALSE(blocked);
    REQUIRE(blocked.error().code == Code::ResourceExceeded);
    REQUIRE(blocked.error().resource);
    REQUIRE(blocked.error().resource->kind == ResourceKind::Iterations);
    REQUIRE(blocked.error().resource->required == 20);
    REQUIRE(blocked.error().resource->observed == 20);
    REQUIRE(take(exhausted.inspect({})).spent.iterations == 20);
    REQUIRE(q->current().position == old_position);
    REQUIRE(q->wake()->epoch().value == 2);
    REQUIRE(q->wake()->rows().size() == 4);
    REQUIRE(second.recovered.total_force == old_force);
}
TEST_CASE("Free wake rollback keeps a recovered gust step immutable across retry",
          "[.gust-reversal][J1-D01][J1-D02][J1-D08]") {
    const Example s(flow::Transport::Free);
    const auto first =
        take(j1::advance_transient(s.m, s.input(s.initial, xyz(0, -2, 1e-5)), budget));
    const auto& out = first.recovered;
    const auto p = out.candidate;
    REQUIRE(p == first.step.endpoint.candidate);
    REQUIRE_FALSE(first.step.fractions.empty());
    REQUIRE(out.a_bal != s.zero);
    REQUIRE(out.dh_v != s.zero);
    REQUIRE(first.step.free_position != s.initial->current().position);
    const auto rate = center(out.rows.front().rate);
    REQUIRE(rate != 0);
    const auto saved = out.total_force;
    const auto position = p->current().position;
    const auto y = s.input(p, xyz(0, -2, -1e-5));
    const auto guess = take(j1::predict_transient(s.m, y, budget));
    REQUIRE(guess.position != position);
    for (std::size_t i = 0; i < position.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(guess.position[i][k] == position[i][k] + first.step.free_velocity[i][k] / 2);
    auto limited = budget;
    limited.solve.iterations = 1;
    const auto failed = j1::advance_transient(s.m, y, limited);
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::NonlinearUnconverged);
    REQUIRE(std::string_view(failed.error().operation.data()) == "j1.iterations");
    REQUIRE(p->current().position == position);
    REQUIRE(p->wake()->epoch().value == 1);
    REQUIRE(p->wake()->rows().size() == 2);
    REQUIRE(out.total_force == saved);
    REQUIRE(center(out.rows.front().rate) == rate);
    const auto next = take(j1::advance_transient(s.m, y, budget));
    REQUIRE(next.step.endpoint.parent == p);
    REQUIRE(next.recovered.candidate->wake()->transport_converged());
    REQUIRE(next.recovered.candidate->wake()->rows().size() == 4);
    REQUIRE(next.recovered.candidate->earlier().position == position);
    REQUIRE(next.recovered.candidate->grid().key.trial > guess.key.trial);
    REQUIRE(next.recovered.candidate->current().time == 1);
    REQUIRE(next.recovered.total_force != saved);
    REQUIRE(out.total_force == saved);
}
} // namespace
