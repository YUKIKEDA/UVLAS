// G3 3.3: independent Heun integration of two interacting, fixed square wings.
#include "transient.hpp"

#include <Eigen/Geometry>
#include <Eigen/LU>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace {
using namespace uvlas;
using Vec = Eigen::Vector3d;
using Ring = std::array<Vec, 4>;
using Pair = std::array<WingHistory, 2>;
constexpr double dt = 1. / 64;
void check(bool ok, const char* why) {
    if (!ok)
        throw std::runtime_error(why);
}

Vec background(double t, const Vec& x) {
    return {10. + .2 * x.y(), .3 * x.z(), .1 - .2 * x.x() + 2 * t};
}

// Coordinate along a filament and perpendicular distance give a second
// expression for the finite, desingularized Biot-Savart integral.
Vec ring(const Ring& line, const Vec& x, double core) {
    Vec v = Vec::Zero();
    for (std::size_t i = 0; i < 4; ++i) {
        const auto& a = line[i];
        const auto& b = line[(i + 1) % 4];
        if (x == a || x == b)
            continue;
        const Vec axis = (b - a).normalized(), normal = axis.cross(x - a);
        const double radius = std::hypot(normal.norm(), core);
        const double u = axis.dot(x - a), w = axis.dot(x - b);
        v += normal * ((u / std::hypot(u, radius) - w / std::hypot(w, radius)) /
                       (4 * std::numbers::pi * radius * radius));
    }
    return v;
}

Ring surface(const WingHistory& w) {
    return {w.grid.row(0), w.grid.row(6), w.grid.row(8), w.grid.row(2)};
}

Vec detached(const WingHistory& w, const Vec& x, double core) {
    Vec v = Vec::Zero();
    const Points* previous = &w.trailing;
    for (const auto& s : w.strips) {
        v += s.circulation[0] *
             ring({previous->row(0), s.downstream.row(0), s.downstream.row(1), previous->row(1)}, x,
                  core);
        previous = &s.downstream;
    }
    return v;
}

Vec velocity(const Pair& states, const Vec& x, double t, double core) {
    Vec v = background(t, x);
    for (const auto& w : states)
        v += w.bound[0] * ring(surface(w), x, core) + detached(w, x, core);
    return v;
}

void update_bound(Pair& states) {
    Eigen::Matrix2d matrix;
    Eigen::Vector2d rhs;
    for (std::size_t i = 0; i < 2; ++i) {
        const Vec x = states[i].grid.row(4);
        rhs[static_cast<Eigen::Index>(i)] = -states[i].relative_flow(4, 2);
        for (std::size_t j = 0; j < 2; ++j) {
            matrix(static_cast<Eigen::Index>(i), static_cast<Eigen::Index>(j)) =
                ring(surface(states[j]), x, 0).z();
            rhs[static_cast<Eigen::Index>(i)] -= detached(states[j], x, 0).z();
        }
    }
    const Eigen::Vector2d gamma = matrix.inverse() * rhs;
    for (std::size_t i = 0; i < 2; ++i)
        states[i].bound[0] = gamma[static_cast<Eigen::Index>(i)];
}

void compare(const PrescribedWake& old, const PrescribedWake& next, double core) {
    const Pair base{old.wings()[0], old.wings()[1]};
    Pair predicted = base;
    const double h = next.time() - old.time();
    for (auto& w : predicted) {
        w.strips.insert(w.strips.begin(), {next.time(), w.trailing, w.bound});
        for (auto& strip : w.strips)
            for (const int j : {0, 1}) {
                const Vec x = strip.downstream.row(j);
                strip.downstream.row(j) += h * velocity(base, x, old.time(), core).transpose();
            }
    }
    update_bound(predicted);
    Pair corrected = predicted;
    double change = 0;
    for (std::size_t w = 0; w < 2; ++w) {
        const auto& result = next.wings()[w];
        check(result.strips.size() == predicted[w].strips.size(), "early retirement");
        for (std::size_t k = 0; k < result.strips.size(); ++k) {
            const auto& from = k ? base[w].strips[k - 1].downstream : base[w].trailing;
            const auto& before = predicted[w].strips[k];
            const auto& actual = result.strips[k];
            check(actual.release_time == before.release_time &&
                      actual.circulation == before.circulation,
                  "strip labels");
            for (const int j : {0, 1}) {
                const Vec x = from.row(j), y = before.downstream.row(j);
                const Vec z = x + .5 * h *
                                      (velocity(base, x, old.time(), core) +
                                       velocity(predicted, y, next.time(), core));
                corrected[w].strips[k].downstream.row(j) = z.transpose();
                change = std::max(change, (z - y).norm());
                check((actual.downstream.row(j).transpose() - z).norm() < 1e-12,
                      "corrected position");
            }
        }
    }
    check(change > 1e-6, "predictor indistinguishable from corrector");
    update_bound(corrected);
    for (std::size_t w = 0; w < 2; ++w)
        check((corrected[w].bound - next.wings()[w].bound).norm() < 1e-12,
              "corrected bound circulation");
}

void free_transport() {
    Points a(9, 3);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            a.row(3 * i + j) << .5 * i, .5 * j, 0.;
    const Points b = a.rowwise() + Eigen::RowVector3d(.25, .125, .5);
    const Points zero = Points::Zero(9, 3);
    const std::array<MovingWing, 2> views{
        {{17, {a, 1, 1}, {10, 0, .15}, zero, zero}, {5, {b, 1, 1}, {10, 0, -.1}, zero, zero}}};
    const FreeWake model{.05, dt, background};
    const PrescribedWake start(0, views);
    const auto first = start.trial_free(dt, views, model);
    compare(start, first, model.core_radius);
    const auto second = first.trial_free(2 * dt, views, model).commit(dt);
    compare(first, second, model.core_radius);
    const auto parent = first.trial_free(2 * dt, views, model).commit(dt);
    auto candidate = second.trial_free(3.5 * dt, views, model);
    compare(second, candidate, model.core_radius);
    check(second == parent, "trial mutated history");
    auto altered = model;
    altered.core_radius = .2;
    const auto rejected = second.trial_free(3.5 * dt, views, altered);
    check((rejected.wings()[0].strips[0].downstream - candidate.wings()[0].strips[0].downstream)
                  .norm() > 1e-6,
          "core radius ignored");
    check(candidate == second.trial_free(3.5 * dt, views, model), "retry changed state");
    const auto accepted = std::move(candidate).commit(dt);
    for (const auto& wing : accepted.wings())
        check(wing.strips.size() == 1 && wing.strips.front().release_time == 3.5 * dt,
              "retirement");
    check(second == parent, "retirement affected parent");
    const auto fourth = accepted.trial_free(4 * dt, views, model);
    compare(accepted, fourth, model.core_radius);
    for (const double invalid : {0., -1., std::numeric_limits<double>::infinity(),
                                 std::numeric_limits<double>::quiet_NaN()}) {
        for (const bool core : {true, false}) {
            auto bad = model;
            (core ? bad.core_radius : bad.retention) = invalid;
            try {
                (void)second.trial_free(3 * dt, views, bad);
            } catch (const std::invalid_argument&) {
                continue;
            }
            throw std::runtime_error("invalid wake policy accepted");
        }
    }
}

void coupled() {
    constexpr TransientLimits limits{40, 1e-8, 1e-11, 1e-12, 1e-9, 1e-10};
    const FreeWake model{.025, dt, background};
    const Points zero = Points::Zero(27, 3);
    Drive drive{0, Vec::Zero(), Vec::Zero(), Vec::Zero(), {10, 0, 0}, Points::Zero(15, 3), zero};
    const InitialWing wing{
        {1, 1, 1, 1, .02, 1e8, .25, 2700}, 1, 2, drive, zero, zero, Points::Zero(15, 3)};
    const auto start = Transient::start(0, 1.225, std::array{wing}, limits);
    drive.gust.col(2).setConstant(.01);
    const auto first = start.trial_free(dt, std::array{drive}, model, limits);
    const auto second = first.trial_free(2 * dt, std::array{drive}, model, limits);
    const auto snapshot = first.trial_free(2 * dt, std::array{drive}, model, limits);
    drive.external(15, 2) = .2;
    const auto direct = second.trial_free(3 * dt, std::array{drive}, model, limits);
    auto one = limits;
    one.iterations = 1;
    bool failed = false;
    try {
        (void)second.trial_free(3 * dt, std::array{drive}, model, one);
    } catch (const std::runtime_error&) {
        failed = true;
    }
    check(failed && second.wake() == snapshot.wake(), "failed trial advanced history");
    const auto retry = second.trial_free(3 * dt, std::array{drive}, model, limits);
    check(direct.wake() == retry.wake() && direct.wings()[0] == retry.wings()[0],
          "coupled retry changed result");
    check(retry.wake().wings()[0].strips.size() == 2 &&
              retry.wake().wings()[0].strips.back().release_time == 2 * dt,
          "retention after coupled convergence");
    auto long_memory = model;
    long_memory.retention = 4 * dt;
    const auto full = second.trial_free(3 * dt, std::array{drive}, long_memory, limits);
    check(full.wake().wings()[0].strips.size() == 3 && full.wings()[0] == retry.wings()[0],
          "retired during coupling");
    // The next expiration has nonzero circulation. Its effect must still be
    // present when calculating the forces for the current step.
    check(retry.wake().wings()[0].strips.back().circulation.norm() > 1e-6, "inactive expiration");
    const auto short_step = retry.trial_free(4 * dt, std::array{drive}, model, limits);
    const auto long_step = retry.trial_free(4 * dt, std::array{drive}, long_memory, limits);
    check(long_step.wake().wings()[0].strips.size() == 3 &&
              short_step.wake().wings()[0].strips.size() == 2 &&
              long_step.wings()[0] == short_step.wings()[0],
          "lost active strip before convergence");
    const auto prescribed = retry.trial(4 * dt, std::array{drive}, drive.wind, limits, dt);
    const auto all = retry.trial(4 * dt, std::array{drive}, drive.wind, limits);
    check(prescribed.wake().wings()[0].strips.size() == 2 &&
              all.wake().wings()[0].strips.size() == 3 && prescribed.wings()[0] == all.wings()[0],
          "prescribed retirement");
}
} // namespace

int main() {
    try {
        free_transport();
        coupled();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
