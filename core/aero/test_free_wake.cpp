#include "aero/free_wake.hpp"
#include "aero/test_wake_support.hpp"
#include "aero/wake_history.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>

namespace {
using namespace uvlas::aero::wake_test;
constexpr FreeWakeLimits policy{
    {budget, 4, 100000, 1e-11, 5., 1e-15}, {1ULL << 20, 16, 64}, 1., 1e-11, 1e-11, 1e-10, 8, 8};
template <unsigned N>
double panel(Vec p, double x, double front, double rear) {
    const Vec a(x, 0, 0), b(x, 1, 0), c(x + 1, 1, 0), d(x + 1, 0, 0);
    return (integral<N>(p, a, c, b, front, rear, front) +
            integral<N>(p, a, d, c, front, rear, rear))
        .z();
}
// Independent regularized doublet integration. The flat wake stays
// planar when both tip velocities satisfy the endpoint equations.
double surface(Vec p, double x, double front, double rear) {
    const auto value = panel<32>(p, x, front, rear);
    REQUIRE(std::abs(value - panel<48>(p, x, front, rear)) < 1e-12);
    return value;
}
double first(Vec p, double shift) {
    return surface(p, shift, 1, 1) + surface(p, shift + 1, 1, 0);
}
struct Grid {
    Wing mesh;
    std::vector<BoundStrength> gamma;
    std::vector<InitialRate> initial;
    std::vector<Station> stations;
    std::vector<MaterialPosition> seed;
    GrowthModel m;
    WakeGrowth::Owner start;
    Kinematics::Owner map;
    Ord count;
    explicit Grid(Ord wings, Transport mode = Transport::Free) : m(model(mode)), count(wings) {
        m.step = {.5, 0};
        for (Ord w = 0; w < count; ++w) {
            const auto offset = 4. * static_cast<double>(w);
            auto id = [&](Ord j) { return PointId{4 * w + j}; };
            const std::array<Position, 4> p{xyz(offset, 0, 0), xyz(offset, 1, 0),
                                            xyz(offset + 1, 1, 0), xyz(offset + 1, 0, 0)};
            for (Ord j = 0; j < 4; ++j)
                mesh.points.push_back({id(j), {7}, 1, p[j], p[j]});
            const Quad q{{FacetId{2 * w}, FacetId{2 * w + 1}},
                         {id(0), id(1), id(2), id(3)},
                         {mesh.edge(id(0), id(1)), mesh.edge(id(1), id(2)), mesh.edge(id(2), id(3)),
                          mesh.edge(id(3), id(0))},
                         mesh.edge(id(0), id(2))};
            mesh.faces.push_back({{w}, Bound{}, q});
            mesh.te.push_back({q.boundary[2].id, w ? 1 : -1});
            gamma.push_back({{w}, {}});
            initial.push_back({{w}, {}});
        }
        mesh.prepare();
        start = value(WakeGrowth::start(
            m, {mesh.contact, gamma, xyz(2, 0, 0), {0}, m.id, m.input_revision}, budget));
    }
    UnsteadyInput input(WakeGrowth::Owner parent, double z, std::span<const double> rates,
                        double shift = .02) {
        const auto t = parent->epoch().value + 1;
        stations.clear();
        seed.clear();
        std::vector<Position> explicit_rates;
        for (Ord w = 0; w < count; ++w) {
            const auto offset = 4. * static_cast<double>(w);
            const auto v = xyz(0, 0, rates[w]);
            explicit_rates.insert(explicit_rates.end(), 4, v);
            stations.push_back({{w}, xyz(offset + .625, .5, 0), xyz(1, 0, 0), xyz(0, 1, 0), v});
            const auto released = parent->material_epoch().value + 1;
            for (Ord e = 0; e < released; ++e)
                for (Ord j : {2u, 3u}) {
                    const double s = j == 2 ? 1. : -1.;
                    seed.push_back(
                        {{{4 * w + j}, {e}},
                         xyz(offset + 1 + static_cast<double>(released - e) + shift * (s + .25),
                             (j == 2 ? 1. : 0.) + shift * (s - .25), shift * (s + .5))});
                }
        }
        std::ranges::reverse(seed);
        std::vector<Index> offsets(3 * explicit_rates.size() + 1);
        auto k = Kinematics::check(mesh.top, {{}, offsets, {}, explicit_rates});
        REQUIRE(k);
        map = *k;
        return {parent,
                mesh.contact,
                map,
                stations,
                seed,
                t == 1 ? std::span<const InitialRate>(initial) : std::span<const InitialRate>{},
                {t},
                m.id,
                m.input_revision,
                xyz(2, 0, z),
                {},
                1.25};
    }
};
FluidSolution checked(const UnsteadyInput& input, std::span<const double> exact) {
    auto solution = solve_free_wake(input, policy);
    if (!solution)
        FAIL("fluid " << static_cast<int>(solution.error().code) << " "
                      << solution.error().operation.data());
    REQUIRE(solution->history.size() > 1);
    REQUIRE(solution->history.front().residual > 1e-5);
    REQUIRE(solution->history.back().fraction == 1.);
    REQUIRE(solution->history.back().correction <= policy.correction_relative);
    REQUIRE(solution->history.back().residual <= policy.residual_relative);
    REQUIRE(solution->usage.steps <= solution->usage.reservation.steps);
    REQUIRE(solution->usage.steps > solution->endpoint.usage.steps);
    for (const auto& step : solution->history) {
        REQUIRE(step.products <= policy.krylov.actions);
        REQUIRE(step.backward_error <= policy.backward_relative);
    }
    const auto& state = solution->endpoint;
    REQUIRE(state.parent == input.parent);
    REQUIRE(state.mapping == input.mapping);
    REQUIRE(state.candidate->transport_converged());
    REQUIRE(state.rows.size() == exact.size());
    for (const auto& row : state.rows) {
        REQUIRE(std::abs(row.equation.circulation - exact[row.equation.station.face.value]) <
                1e-10);
        REQUIRE(std::abs(center(row.equation.residual)) < 1e-11);
    }
    REQUIRE(state.candidate->rows().size() == input.positions.size());
    for (const auto& r : state.candidate->rows()) {
        const auto id = r.id.point.value;
        const auto age = state.candidate->material_epoch().value - r.id.epoch.value;
        const Vec ref(static_cast<double>(4 * (id / 4) + 1 + age), id % 4 == 2 ? 1. : 0., 0.);
        REQUIRE((to_vec(r.position) - ref).norm() < 1e-10);
        for (auto v : r.residual)
            REQUIRE(std::abs(center(v)) < 1e-12);
        const auto old = input.parent->free_intervals() && input.epoch.value == 1
                             ? Stencil::Trapezoid
                             : Stencil::Bdf2;
        REQUIRE(r.stencil == (age == 1 ? Stencil::Birth : old));
    }
    return std::move(*solution);
}
TEST_CASE("A free sheet retains its two clocks, trapezoids and replay velocities",
          "[aero][UW-D03][UW-D04][J1-D03][J1-D04][IO4-06]") {
    Grid grid(1);
    const BoundFrame frame{grid.mesh.contact, grid.gamma,           xyz(2, 0, 0), {0},
                           grid.m.id,         grid.m.input_revision};
    std::vector<MaterialPosition> rows;
    for (Ord e : {0u, 1u})
        for (Ord j : {2u, 3u})
            rows.push_back({{{j}, {e}}, xyz(3. - static_cast<double>(e), j == 2 ? 1. : 0., 0.)});
    auto wrong = grid.m;
    wrong.transport = Transport::Prescribed;
    REQUIRE_FALSE(WakeGrowth::start_free(wrong, frame, 2, rows, budget));
    REQUIRE_FALSE(WakeGrowth::start_free(grid.m, frame, 0, {}, budget));
    REQUIRE_FALSE(WakeGrowth::start_free(grid.m, frame, 1, rows, budget));
    const auto initial = value(WakeGrowth::start_free(grid.m, frame, 2, rows, budget));
    auto short_budget = budget;
    short_budget.material_points = 3;
    auto too_many = WakeGrowth::start_free(grid.m, frame, 2, rows, short_budget);
    REQUIRE_FALSE(too_many);
    REQUIRE(too_many.error().code == Code::ResourceExceeded);
    short_budget = budget;
    short_budget.scatter.local.budget = P1Limits{initial->usage().reservation, Admission::Estimate};
    REQUIRE(short_budget.scatter.local.budget->capacity.steps > 0);
    --short_budget.scatter.local.budget->capacity.steps;
    auto shortage = WakeGrowth::start_free(grid.m, frame, 2, rows, short_budget);
    REQUIRE_FALSE(shortage);
    REQUIRE(shortage.error().code == Code::ResourceExceeded);
    const WakeHistoryLimits caps{1ULL << 20, budget};
    auto replay = [&](const WakeGrowth::Owner& w) {
        auto bytes = save_wake_history(*w, {11}, caps);
        REQUIRE(bytes);
        const WakeHistoryKey key{grid.m, w->epoch(), {11}};
        auto copy = value(restore_wake_history(key, grid.mesh.contact, *bytes, caps));
        REQUIRE(copy->free_intervals() == 2);
        REQUIRE_FALSE(copy->prescribed_sheet());
        REQUIRE(copy->material_epoch().value == copy->epoch().value + 2);
        auto check = save_wake_history(*copy, {11}, caps);
        REQUIRE(check);
        REQUIRE(*bytes == *check);
        if (w->epoch().value == 1) {
            // One bound face, four traces, six startup rows, two old
            // TE speeds. Corrupt the first old material velocity and
            // recompute the checksum. Replay must recheck the trapezoid.
            constexpr Ord velocity =
                136 + 2 * (8 + 24) + (8 + 4 * 32) + (8 + 6 * 128) + (8 + 2 * 96) + 8;
            auto changed = *bytes;
            REQUIRE(changed.size() > velocity + 32);
            changed.at(velocity + 6) ^= 0x10;
            boost::hash2::sha2_256 hash;
            hash.update(changed.data(), changed.size() - 32);
            const auto tag = hash.result();
            std::copy(tag.begin(), tag.end(), changed.end() - 32);
            auto rejected = restore_wake_history(key, grid.mesh.contact, changed, caps);
            REQUIRE_FALSE(rejected);
            REQUIRE(rejected.error().code == Code::CheckpointCorrupt);
        }
        bytes->at(96) ^= 1;
        REQUIRE_FALSE(restore_wake_history(key, grid.mesh.contact, *bytes, caps));
        return copy;
    };
    const auto start = replay(initial);
    // With uniform flow and zero circulation, all material advances one
    // metre per step. Newton must recover it from a displaced trial.
    const auto input = grid.input(start, 0, std::array{0.});
    const auto first = checked(input, std::array{0.}).endpoint.candidate;
    REQUIRE(first->rows().size() == 6);
    auto parent = replay(first);
    auto next = grid.input(parent, 0, std::array{0.}, 0.);
    const auto second = solve_free_wake(next, policy);
    REQUIRE(second);
    REQUIRE(second->endpoint.candidate->rows().size() == 8);
    for (const auto& row : second->endpoint.candidate->rows())
        REQUIRE(row.stencil == (row.id.epoch.value < 3 ? Stencil::Bdf2 : Stencil::Birth));
    replay(second->endpoint.candidate);
    // Replay and uninterrupted execution must produce the same next stencil.
    next.parent = first;
    const auto uninterrupted = solve_free_wake(next, policy);
    REQUIRE(uninterrupted);
    const auto live = save_wake_history(*uninterrupted->endpoint.candidate, {11}, caps);
    const auto resumed = save_wake_history(*second->endpoint.candidate, {11}, caps);
    REQUIRE(live);
    REQUIRE(resumed);
    REQUIRE(*live == *resumed);
    // Repeat with a closed tail. All retained initial particles use
    // their own old velocity, even after dropping epoch zero.
    auto closed = grid.input(start, 0, std::array{0.}, 0.);
    closed.window = FixedAge{2};
    std::erase_if(grid.seed, [](const auto& r) { return !r.id.epoch.value; });
    closed.positions = grid.seed;
    auto cap = policy;
    cap.endpoint.growth.material_points = 4;
    const auto shifted = solve_free_wake(closed, cap);
    REQUIRE(shifted);
    const auto& w = *shifted->endpoint.candidate;
    REQUIRE(w.rows().size() == 4);
    REQUIRE(w.rows()[0].id.epoch.value == 1);
    REQUIRE(w.rows()[0].stencil == Stencil::Trapezoid);
    REQUIRE(w.rows()[2].stencil == Stencil::Birth);
    REQUIRE(w.transport_converged());
    REQUIRE_FALSE(save_wake_history(w, {11}, caps));
    REQUIRE(start->rows().size() == 4);
}
TEST_CASE("Free wake solves interacting wings from unordered displaced tips",
          "[aero][UW-D03][UW-D04][J1-D01][N4-05]") {
    Grid grid(2);
    const Vec a(2, 0, 0), b(6, 0, 0);
    const double x = .25;
    const double y = x * (first(a, 0) - first(b, 0)) / (first(b, 4) - first(a, 4));
    const auto field = [&](Vec p) { return x * first(p, 0) + y * first(p, 4); };
    const double z = -field(a);
    REQUIRE(std::abs(z + field(b)) < 1e-12);
    const std::array rates{z + field(Vec(.625, .5, 0)), z + field(Vec(4.625, .5, 0))};
    auto input = grid.input(grid.start, z, rates);
    const auto result = checked(input, std::array{x, y});
    REQUIRE(result.endpoint.candidate->bands().size() == 4);
    REQUIRE(std::abs(result.endpoint.candidate->bands()[3].mu.hi + y) < 1e-10);
    REQUIRE(grid.start->rows().empty());
}
TEST_CASE("A second release solves the parent TE velocity and BDF2 history together",
          "[aero][UW-D03][UW-D04][J1-D01][N4-05]") {
    Grid grid(1);
    const Vec tip(2, 0, 0), mature(3, 0, 0), sample(.625, .5, 0);
    const double g = .375, z = -g * first(tip, 0);
    const auto in = grid.input(grid.start, z, std::array{z + g * first(sample, 0)});
    auto first_solution = checked(in, std::array{g});
    const auto parent = first_solution.endpoint.candidate;
    const double v0 = z + g * first(Vec(1, 0, 0), 0);
    const auto known = [&](Vec p) { return g * (surface(p, 1, 0, 1) + surface(p, 2, 1, 0)); };
    // Set the mature velocity to zero and the new velocity to -v0.
    // With h=1/2 both rows then move one metre parallel to the chord.
    const double g2 = (-v0 - known(tip) + known(mature)) / (first(tip, 0) - first(mature, 0));
    const auto field = [&](Vec p) { return g2 * first(p, 0) + known(p); };
    const double z2 = -field(mature);
    REQUIRE(std::abs(z2 + field(tip) + v0) < 1e-12);
    const auto next = grid.input(parent, z2, std::array{z2 + field(sample)});
    const auto second = checked(next, std::array{g2});
    REQUIRE(std::abs(center(second.endpoint.rows.front().rate) - (3 * g2 - 4 * g)) < 1e-10);
    REQUIRE(parent->rows().size() == 2);
    REQUIRE(parent->epoch().value == 1);
    REQUIRE(std::abs(second.endpoint.candidate->bands()[1].mu.hi - g) < 1e-10);
}
TEST_CASE("Rejected fluid corrections preserve the parent and retain sub-ulp position updates",
          "[aero][UW-D08][J1-D01][N4-05]") {
    Grid grid(1);
    auto input = grid.input(grid.start, 0, std::array{0.}, 0.);
    input.wind[0].lo = 0x1p-54;
    for (auto& p : grid.seed)
        p.position[0].lo = 0x1p-55;
    auto limits_in = policy;
    limits_in.endpoint.growth.birth_tolerance = 0x1p-60;
    const auto rejected = [&](FreeWakeLimits l, Code expected) {
        const auto result = solve_free_wake(input, l);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
        REQUIRE(grid.start->rows().empty());
    };
    auto low = limits_in;
    low.krylov.actions = 1;
    rejected(low, Code::ResourceExceeded);
    low = limits_in;
    low.krylov.bytes = 1;
    rejected(low, Code::ResourceExceeded);
    low = limits_in;
    low.endpoint.growth.material_points = 1;
    rejected(low, Code::ResourceExceeded);
    std::stop_source source;
    source.request_stop();
    const auto cancelled = solve_free_wake(input, limits_in, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    auto result = solve_free_wake(input, limits_in);
    if (!result)
        FAIL("word pair " << static_cast<int>(result.error().code) << " "
                          << result.error().operation.data());
    for (const auto& row : result->endpoint.candidate->rows()) {
        REQUIRE(row.position[0].hi == 2.);
        // Both tips move. Normalization by sqrt(2) is rounded; check
        // the low word to binary64 precision, not a bitwise Krylov path.
        REQUIRE(std::abs(row.position[0].lo - 0x1p-56) <= 0x1p-105);
        REQUIRE(std::abs(center(row.residual[0])) <= 0x1p-105);
    }
    REQUIRE(grid.seed.front().position[0].lo == 0x1p-55);
    REQUIRE(grid.start->rows().empty());
    low = limits_in;
    low.endpoint.growth.scatter.local.budget =
        P1Limits{result->usage.reservation, Admission::Estimate};
    low.endpoint.growth.scatter.local.budget->capacity.steps--;
    rejected(low, Code::ResourceExceeded);
}
TEST_CASE("An exact first Newton update still needs a confirmed small increment",
          "[aero][UW-D08][J1-D01][N4-05]") {
    Grid grid(1);
    const auto input = grid.input(grid.start, 0, std::array{0.}, 0.);
    grid.seed.front().position[0].hi += .0625;
    auto limit = policy;
    limit.iterations = 1;
    const auto short_run = solve_free_wake(input, limit);
    REQUIRE_FALSE(short_run);
    REQUIRE(short_run.error().code == Code::NonlinearUnconverged);
    REQUIRE(grid.start->rows().empty());
    limit.iterations = 2;
    auto result = solve_free_wake(input, limit);
    if (!result)
        FAIL("exact step " << static_cast<int>(result.error().code) << " "
                           << result.error().operation.data());
    REQUIRE(result->history.size() == 3);
    REQUIRE(result->history[1].correction == .0625);
    REQUIRE(result->history[2].correction == 0);
    REQUIRE(result->history[2].residual == 0);
    auto stale = input;
    stale.epoch.value++;
    const auto invalid = solve_free_wake(stale, limit);
    REQUIRE_FALSE(invalid);
    REQUIRE(invalid.error().code == Code::StaleGeneration);
    Grid prescribed(1, Transport::Prescribed);
    const auto wrong =
        solve_free_wake(prescribed.input(prescribed.start, 0, std::array{0.}), limit);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::Unsupported);
}
} // namespace
