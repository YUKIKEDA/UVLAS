#include "aero/test_wake_support.hpp"
namespace {
using namespace uvlas::aero::wake_test;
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
          "[aero][UW-D03][UW-D04][J1-D01]") {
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
