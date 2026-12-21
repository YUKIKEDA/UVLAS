#include "coupled/initial_history.hpp"
#include "coupled/test_j1_plate.hpp"

#include <boost/hash2/sha2.hpp>

#include <bit>

namespace {
namespace flow = uvlas::aero::detail;
using Bytes = j1::InitialHistory;
using U = std::uint64_t;
constexpr j1::InitialHistoryLimits history{{{10000000, cap, cap}, 1000000}, 12000000};
constexpr flow::GrowthLimits growth{
    6,
    {100000, 100000},
    {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
const j1::ForceCaps caps{Q(1, 100000000), Q(1, 100000000)};
const j1::InitialLimits budget{
    {plan,
     {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact},
     {growth, 4, 10000, 1e-12, 10., 1e-15},
     10.,
     caps,
     caps},
    {4096, 0},
    {1, 1, 1, 1, 1, 1},
    cap};
struct Fixture {
    Plate p = make_plate(Q(1, 8));
    PgTraceId id = p.chart.data().id;
    PgValues r = p.free(p.reference), zero = PgValues(p.reference.size()), u = p.free(zero),
             load = zero;
    j1::TransientModel model{{p.trial(), 3, Q(1, 2)},
                             {conditions(0).key, 1, 1},
                             {{1}, 42, {.5, 0}, {.75, 0}, flow::Transport::Free},
                             1.25};
    j1::InitialForcing input() const {
        auto rate = xyz(0, 0, .25);
        rate[2].lo = 0x1p-70;
        return {{{id, r}, {id, u}, {id, load}}, xyz(0, -2, 0), rate};
    }
    auto next(const j1::TransientParent::Owner& owner) const {
        auto key = model.grid.key;
        ++key.trial;
        std::vector<flow::MaterialPosition> x, dx;
        for (const auto& node : owner->wake()->front()) {
            const uvlas::aero::Material material{node.id.point, {0}};
            auto point = node.position;
            point[1].hi -= 1;
            x.push_back({material, point});
            dx.push_back({material, {}});
        }
        return take(j1::transient_action(
            model, {owner, key, Q(1, 2), {{id, r}, {id, u}, {id, zero}}, x, xyz(0, -2, 0), {}},
            {owner, key, {{id, u}, {id, u}, {id, zero}}, dx, {}, {}}, budget.transient));
    }
};
TEST_CASE("Rebuilt nonzero acceleration and rate reproduce the first BDF2 trial",
          "[IO4-06][J1-D03][J1-D08][UW-D03]") {
    Fixture f;
    // Use a negative Cartesian load whose reduced numerator and denominator
    // each need more than one word. The wind derivative drives added mass.
    const boost::multiprecision::cpp_int unit = boost::multiprecision::cpp_int(1) << 80;
    f.load.at(f.p.chart.data().free_columns.front())[0] = Q(-unit - 3, 16 * unit + 1);
    const auto live = take(j1::initialize_empty(f.model, f.input(), budget));
    const auto data = take(j1::save_initial_history(f.model, f.input(), live, budget, history));
    auto exact = history;
    exact.bytes = data.size();
    f.load.clear();
    const auto replay = take(j1::restore_initial_history(f.model, data, budget, exact));
    REQUIRE(replay.parent != live.parent);
    REQUIRE(replay.parent->wake()->rows().empty());
    REQUIRE(replay.parent->wake()->epoch().value == 0);
    REQUIRE(replay.parent->earlier().origin == PlateOrigin::Taylor);
    REQUIRE(replay.parent->earlier().time == -Q(1, 2));
    REQUIRE(replay.parent->initial().size() == 1);
    const auto rate = replay.parent->initial()[0].rate;
    REQUIRE(std::abs(rate.hi) > 1e-5);
    REQUIRE(std::bit_cast<U>(rate.hi) == std::bit_cast<U>(live.parent->initial()[0].rate.hi));
    REQUIRE(replay.plate.balance.acceleration == live.plate.balance.acceleration);
    REQUIRE(replay.total_force == live.total_force);
    REQUIRE(replay.flow_residual == live.flow_residual);
    REQUIRE(replay.plate.balance.support == live.plate.balance.support);
    for (std::size_t i = 0; i < f.zero.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(replay.parent->earlier().velocity[i][k] ==
                    -live.plate.balance.acceleration[i][k] / 2);
    const auto a = f.next(live.parent), b = f.next(replay.parent);
    REQUIRE(a.structure.value.balance.original == b.structure.value.balance.original);
    REQUIRE(a.structure.value.balance.acceleration == b.structure.value.balance.acceleration);
    REQUIRE(a.aerodynamic.value.force == b.aerodynamic.value.force);
    REQUIRE(a.aerodynamic.value.force != f.zero);
    // Gamma_1=Gamma_0=0, Gamma_-1=-h*rate. Its derivative at h is -rate/2.
    REQUIRE(std::abs(center(b.flow.value.rows.at(0).rate) + rate.hi / 2) < 1e-12);
    REQUIRE(take(j1::save_transient_parent(f.model, a, budget.transient, history.blocks)).digest ==
            take(j1::save_transient_parent(f.model, b, budget.transient, history.blocks)).digest);
}
U read(const Bytes& bytes, U at) {
    U x = 0;
    for (unsigned i = 0; i < 8; ++i)
        x |= U(bytes.at(at + i)) << (i * 8);
    return x;
}
void seal(Bytes& bytes) {
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), bytes.size() - 32);
    const auto d = hash.result();
    std::ranges::copy(d, bytes.end() - 32);
}
TEST_CASE("Startup replay rejects inconsistent forcing, stale keys and rehashed histories",
          "[IO4-06][J1-D03][J1-D08][UW-D03]") {
    Fixture f;
    f.model.growth.transport = flow::Transport::Prescribed;
    auto live = take(j1::initialize_empty(f.model, f.input(), budget));
    const auto data = take(j1::save_initial_history(f.model, f.input(), live, budget, history));
    auto reject = [&](const Bytes& bytes, Code reason = Code::CheckpointCorrupt) {
        const auto r = j1::restore_initial_history(f.model, bytes, budget, history);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == reason);
    };
    auto changed = data;
    changed.back() ^= 1;
    reject(changed);
    const auto wake = 48 + read(data, 40);
    const auto rates = wake + 8 + read(data, wake);
    REQUIRE(read(data, rates) == 1);
    const auto wind = rates + 32, load = wind + 96;
    REQUIRE(read(data, wind + 88) == std::bit_cast<U>(0x1p-70));
    // Tamper with the bound record, face ID, rate low word, wind,
    // wind derivative and load sign. The outer digest is recomputed.
    for (auto offset : {wake + 8, rates + 8, rates + 24, wind + 22, wind + 86, load + 8}) {
        CAPTURE(offset);
        auto bad = data;
        bad.at(offset) ^= 1;
        seal(bad);
        reject(bad);
    }
    changed = data;
    changed.erase(changed.end() - 33);
    seal(changed);
    reject(changed);
    ++f.model.grid.key.generation;
    reject(data, Code::StaleGeneration);
    --f.model.grid.key.generation;
    auto low = history;
    low.bytes = data.size() - 1;
    REQUIRE_FALSE(j1::save_initial_history(f.model, f.input(), live, budget, low));
    REQUIRE_FALSE(j1::restore_initial_history(f.model, data, budget, low));
    std::stop_source stop;
    stop.request_stop();
    auto stopped = j1::restore_initial_history(f.model, data, budget, history, stop.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto other = f.input();
    other.wind_rate[2].hi = .5;
    REQUIRE_FALSE(j1::save_initial_history(f.model, other, live, budget, history));
    live.plate.balance.acceleration.front()[0] += 1;
    REQUIRE_FALSE(j1::save_initial_history(f.model, f.input(), live, budget, history));
    REQUIRE(j1::restore_initial_history(f.model, data, budget, history));
}
} // namespace
