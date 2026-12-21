// G3 3.2: coupled startup and variable-step dynamics.
#include "shell.hpp"
#include "transfer.hpp"
#include "transient.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace uvlas;
using Vec = Eigen::Vector3d;
const Plate plate{1, 1, 1., 1., .02, 1.e8, .25, 2700.};
constexpr TransientLimits limits{40, 1e-8, 1e-11, 1e-12, 1e-9, 1e-10};
constexpr double rho = 1.225;
const Vec convection{16, 0, 0};

void check(bool ok, const char* what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <class Exception, class F>
void rejects(F run) {
    try {
        run();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error("invalid dynamic state accepted");
}

Drive drive(int w, double t) {
    Drive d{static_cast<std::size_t>(w),
            {2. * w, .125 * w, .5 * w},
            Vec::Zero(),
            Vec::Zero(),
            convection,
            Points::Zero(15, 3),
            Points::Zero(27, 3)};
    d.gust.col(2).setConstant((1 - 2 * w) * 32 * t * t);
    d.external(15, 2) = t * (1 + w);
    return d;
}
InitialWing initial(int w) {
    return {
        plate, 1, 2, drive(w, 0), Points::Zero(27, 3), Points::Zero(27, 3), Points::Zero(15, 3)};
}

void balance(const Transient& state, std::span<const Drive> drives) {
    const auto h = transfer(plate, 1, 2);
    for (std::size_t w = 0; w < drives.size(); ++w) {
        const auto& s = state.wings()[w];
        const auto& d = drives[w];
        const auto& a = state.wake().wings()[w];
        const Points expected_grid =
            (h * (reference(plate) + s.displacement)).eval().rowwise() + d.position.transpose();
        check((a.grid - expected_grid).norm() < 1e-12, "grid state");
        const Points velocity = (h * s.velocity).eval().rowwise() + d.velocity.transpose();
        check((a.relative_flow - ((d.gust - velocity).rowwise() + d.wind.transpose())).norm() <
                  1e-12,
              "relative flow");
        Points acceleration = s.acceleration;
        for (int k = 0; k < 27; k += 3)
            acceleration.row(k) += d.acceleration.transpose();
        const Eigen::VectorXd inertia =
            mass(plate) * Eigen::Map<const Eigen::VectorXd>(acceleration.data(), 81);
        const Points force = assemble_displacement(plate, s.displacement).internal +
                             Eigen::Map<const Points>(inertia.data(), 27, 3) - d.external -
                             h.transpose() * s.aerodynamic;
        for (int k = 0; k < 27; ++k) {
            if (k % 9 >= 3)
                check(force.row(k).cwiseAbs().maxCoeff() <= limits.force, "dynamic balance");
            else
                check(s.displacement.row(k).isZero(0) && s.velocity.row(k).isZero(0) &&
                          s.acceleration.row(k).isZero(0),
                      "clamp");
        }
        check(s.residual <= limits.force && a.residual <= limits.flow, "residual");
    }
}

// Distinct expression: differentiate the Lagrange basis at t2.
template <class Field>
void derivative(const Transient& a, const Transient& b, const Transient& c, const Field& u,
                const Field& v, const Field& w, const Field& rate) {
    const double x = a.wake().time(), y = b.wake().time(), z = c.wake().time();
    const Field expected = (z - y) / ((x - y) * (x - z)) * u + (z - x) / ((y - x) * (y - z)) * v +
                           ((z - x) + (z - y)) / ((z - x) * (z - y)) * w;
    check((expected - rate).norm() < 1e-11, "BDF2 derivative");
}

void coupled() {
    const auto start = Transient::start(0, rho, std::array{initial(0), initial(1)}, limits);
    for (const auto& w : start.wings())
        check(w.acceleration.isZero(0) && w.circulation_rate.isZero(0), "startup from rest");
    constexpr double t1 = 1. / 128, t2 = 5. / 256;
    const std::array d1{drive(0, t1), drive(1, t1)}, d2{drive(0, t2), drive(1, t2)};
    const auto first = start.trial(t1, d1, convection, limits);
    const auto saved = first;
    auto short_run = limits;
    short_run.iterations = 1;
    rejects<IterationLimit>([&] { (void)first.trial(t2, d2, convection, short_run); });
    check(first.wake() == saved.wake() && std::ranges::equal(first.wings(), saved.wings()),
          "failed step changed parent");
    const auto second = first.trial(t2, d2, convection, limits);
    const auto repeat = saved.trial(t2, d2, convection, limits);
    check(second.wake() == repeat.wake() && std::ranges::equal(second.wings(), repeat.wings()),
          "retry");
    balance(first, d1);
    balance(second, d2);
    for (int j : {0, 1}) {
        const auto& a = start.wings()[j];
        const auto& b = first.wings()[j];
        const auto& c = second.wings()[j];
        const auto& g = start.wake().wings()[j].bound;
        const auto& h = first.wake().wings()[j].bound;
        const auto& k = second.wake().wings()[j].bound;
        check((b.displacement - a.displacement - .5 * t1 * (a.velocity + b.velocity)).norm() <
                      1e-13 &&
                  (b.velocity - a.velocity - .5 * t1 * (a.acceleration + b.acceleration)).norm() <
                      1e-13 &&
                  (h - g - .5 * t1 * (a.circulation_rate + b.circulation_rate)).norm() < 1e-13,
              "trapezoidal startup");
        derivative(start, first, second, a.displacement, b.displacement, c.displacement,
                   c.velocity);
        derivative(start, first, second, a.velocity, b.velocity, c.velocity, c.acceleration);
        derivative(start, first, second, g, h, k, c.circulation_rate);
        check(second.wake().wings()[j].strips.size() == 2 &&
                  second.wake().wings()[j].strips[0].circulation == h,
              "extra trial strip or wrong strength");
        check(c.displacement.norm() > 1e-10 && c.aerodynamic.norm() > 1e-6, "missing response");
    }
    std::cout << "iterations " << first.iterations() << " " << second.iterations() << " tip "
              << second.wings()[0].displacement(15, 2) << "\n";
}

// Prescribed support translation at constant acceleration. Uniform body force
// integrates exactly with Q2 Simpson weights and the even thickness moments.
Drive translation(double t) {
    auto d = drive(0, 0);
    d.position.z() = .5 * t * t;
    d.velocity.z() = t;
    d.acceleration.z() = 1;
    d.gust.col(2).setConstant(t);
    constexpr std::array weight{1., 4., 1.};
    for (int i : {0, 1, 2})
        for (int j : {0, 1, 2}) {
            const int k = 3 * (3 * i + j);
            d.external(k, 2) = plate.density * plate.thickness * weight[i] * weight[j] / 36.;
            d.external(k + 2, 2) = d.external(k, 2) / 3.;
        }
    return d;
}

void prescribed() {
    auto in = initial(0);
    in.drive = translation(0);
    in.inflow_rate.col(2).setOnes();
    const auto start = Transient::start(0, rho, std::array{in}, limits);
    const auto first = start.trial(.007, std::array{translation(.007)}, convection, limits);
    const auto second = first.trial(.019, std::array{translation(.019)}, convection, limits);
    for (const auto* state : {&start, &first, &second}) {
        const auto& s = state->wings()[0];
        check(s.displacement.norm() < 1e-13 && s.velocity.norm() < 1e-12 &&
                  s.acceleration.norm() < 1e-10 && s.aerodynamic.norm() < 1e-10,
              "rigid translation or inertia");
        balance(*state, std::array{translation(state->wake().time())});
    }
}

void initial_acceleration() {
    auto in = initial(0);
    in.drive.external(15, 2) = .1;
    in.inflow_rate.col(2).setConstant(2.);
    const auto start = Transient::start(0, rho, std::array{in}, limits);
    const auto& s = start.wings()[0];
    check(s.acceleration.norm() > 1e-5 && s.circulation_rate.norm() > 1e-5, "initial consistency");
    balance(start, std::array{in.drive});
    const auto h = transfer(plate, 1, 2);
    // Frozen geometry, gamma(t0)=0. A separate flow perturbation includes
    // the surface acceleration obtained from the dynamic equilibrium.
    const Points velocity = h * s.acceleration;
    const auto& air = start.wake().wings()[0];
    for (int j : {0, 1}) {
        const int k = 6 + 2 * j;
        Vec v = in.inflow_rate.row(k) - velocity.row(k);
        for (int p : {0, 1}) {
            const int a = 2 * p;
            v += s.circulation_rate[p] * ring_velocity({air.grid.row(a), air.grid.row(a + 10),
                                                        air.grid.row(a + 12), air.grid.row(a + 2)},
                                                       air.grid.row(k));
        }
        check(std::abs(v.z()) < 1e-10, "differentiated no penetration");
    }
    in.drive.wind.z() = 1;
    rejects<std::invalid_argument>([&] { (void)Transient::start(0, rho, std::array{in}, limits); });
    in.drive.wind.z() = 0;
    in.velocity(0, 0) = 1;
    rejects<std::invalid_argument>([&] { (void)Transient::start(0, rho, std::array{in}, limits); });
}
// The sheared plate has z velocity x*y/4 in material coordinates. Its
// initial normal rate dotted with the wind is -4*y, canceled by the gust rate.
void moving_initial_data() {
    auto in = initial(0);
    for (int i = 0; i <= 2; ++i)
        for (int j = 0; j <= 2; ++j) {
            const int k = 3 * (3 * i + j);
            in.displacement(k, 0) = j / 2048.;
            in.velocity(k, 2) = i * j / 16.;
        }
    in.drive.gust = transfer(plate, 1, 2) * in.velocity;
    in.drive.external = assemble_displacement(plate, in.displacement).internal;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 5; ++j)
            in.inflow_rate(5 * i + j, 2) = j;
    const auto state = Transient::start(0, rho, std::array{in}, limits);
    const auto& w = state.wings()[0];
    check(w.displacement == in.displacement && w.velocity == in.velocity, "initial fields");
    check(w.circulation_rate.norm() < 1e-12 && w.acceleration.norm() < 1e-12, "moving normal");
    constexpr double dt = 1. / 512;
    auto d = in.drive;
    d.gust += dt * in.inflow_rate;
    const auto next = state.trial(dt, std::array{d}, convection, limits);
    balance(next, std::array{d});
    const auto& v = next.wings()[0];
    check((v.displacement - w.displacement - .5 * dt * (w.velocity + v.velocity)).norm() < 1e-12,
          "initial velocity");
    rejects<std::invalid_argument>(
        [&] { (void)next.trial(dt, std::array{d}, convection, limits); });
}
// A right derivative of the solved circulation probes motion of bound and
// detached vortices, moving collocation points and the infinitesimal new strip.
void initial_wake() {
    std::array inputs{initial(0), initial(1)};
    for (int w : {0, 1}) {
        auto& in = inputs[w];
        in.drive.wind.z() = .5 - .75 * w;
        in.inflow_rate.col(2).setConstant(.5 + w);
        in.velocity(15, 2) = .125;
        for (int k : {0, 1}) {
            Points back(3, 3);
            for (int j : {0, 1, 2})
                back.row(j) << 2 * w + 1. + .25 * (k + 1), .125 * w + .5 * j,
                    .5 * w + .03125 * (k + 1) * j;
            in.strips.push_back(
                {-k / 64., back, Eigen::Vector2d(.0625 * (w + 1), -.125 * (k + 1))});
        }
    }
    const auto start = Transient::start(0, rho, inputs, limits, convection);
    balance(start, std::array{inputs[0].drive, inputs[1].drive});
    const auto shifted = [&](double t) {
        const auto h = transfer(plate, 1, 2);
        std::array<Points, 2> x, v, g;
        std::vector<MovingWing> views;
        for (int w : {0, 1}) {
            const auto& a = start.wake().wings()[w];
            const auto& d = inputs[w].drive;
            x[w] = a.grid + t * (h * inputs[w].velocity);
            v[w] = h * (inputs[w].velocity + t * start.wings()[w].acceleration);
            g[w] = d.gust + t * inputs[w].inflow_rate;
            views.push_back({d.id, {x[w], 1, 2}, d.wind, g[w], v[w]});
        }
        return start.wake().trial(t, views, convection);
    };
    constexpr double h = 1. / 1048576;
    const auto b = shifted(h), c = shifted(2 * h);
    for (int w : {0, 1}) {
        const auto& a = start.wake().wings()[w];
        check(a.strips == inputs[w].strips && a.bound.norm() > 1e-3, "seeded wake");
        const Eigen::VectorXd rate =
            (-3 * a.bound + 4 * b.wings()[w].bound - c.wings()[w].bound) / (2 * h);
        const double error = (start.wings()[w].circulation_rate - rate).norm();
        std::cout << "initial derivative error " << error << "\n";
        check(error < 1e-6, "initial circulation derivative");
    }
    auto bad = inputs;
    bad[1].strips[1].release_time = 0.;
    rejects<std::invalid_argument>(
        [&] { (void)Transient::start(0, rho, bad, limits, convection); });
    bad = inputs;
    bad[0].strips[0].downstream.resize(2, 3);
    rejects<std::invalid_argument>(
        [&] { (void)Transient::start(0, rho, bad, limits, convection); });
    auto short_run = limits;
    short_run.iterations = 1;
    rejects<IterationLimit>([&] { (void)Transient::start(0, rho, inputs, short_run, convection); });
}

void discontinuity() {
    constexpr double step = 1. / 128, event = 2 * step;
    auto initial_data = initial(0);
    initial_data.drive.next_discontinuity = event;
    const auto start = Transient::start(0, rho, std::array{initial_data}, limits);
    const auto first = start.trial(step, std::array{drive(0, step)}, convection, limits);
    const std::array beyond{drive(0, 3 * step)};
    rejects<std::invalid_argument>(
        [&] { (void)first.trial(3 * step, beyond, convection, limits); });
    const auto left = first.trial(event, std::array{drive(0, event)}, convection, limits);
    rejects<std::invalid_argument>([&] { (void)left.trial(3 * step, beyond, convection, limits); });
    const auto saved = left;
    auto d = drive(0, event);
    d.gust.col(2).array() += .25;
    d.external(15, 2) += .5;
    const std::array rates{Points(Points::Zero(15, 3))};
    auto short_run = limits;
    short_run.iterations = 1;
    rejects<IterationLimit>(
        [&] { (void)left.restart(event, std::array{d}, rates, convection, short_run, 1e-10); });
    const auto right = left.restart(event, std::array{d}, rates, convection, limits, 1e-10);
    auto exact = limits;
    exact.iterations = right.iterations();
    const auto boundary = left.restart(event, std::array{d}, rates, convection, exact, 1e-10);
    check(boundary.iterations() == exact.iterations && boundary.wake() == right.wake(),
          "restart budget");
    --exact.iterations;
    rejects<IterationLimit>(
        [&] { (void)left.restart(event, std::array{d}, rates, convection, exact, 1e-10); });
    std::cout << "restart iterations " << right.iterations() << "\n";
    check(left.wake() == saved.wake() && std::ranges::equal(left.wings(), saved.wings()),
          "failed restart");
    balance(right, std::array{d});
    const auto& a = left.wake().wings()[0];
    const auto& b = right.wake().wings()[0];
    const auto& s = right.wings()[0];
    check(a.grid == b.grid && a.strips == b.strips &&
              left.wings()[0].displacement == s.displacement,
          "event advanced geometry");
    const Points dv = s.velocity - left.wings()[0].velocity;
    check((a.bound - b.bound).norm() > 1e-3 && dv.norm() > 1e-5, "gust jump");
    const Eigen::VectorXd momentum = mass(plate) * Eigen::Map<const Eigen::VectorXd>(dv.data(), 81);
    Points impulse = Points::Zero(15, 3);
    for (int j : {0, 1}) {
        const int k = 2 * j;
        const Vec u = a.grid.row(k + 10) - a.grid.row(k), v = a.grid.row(k + 12) - a.grid.row(k),
                  z = a.grid.row(k + 2) - a.grid.row(k);
        impulse.row(k + 6) =
            -.5 * rho * (b.bound[j] - a.bound[j]) * (u.cross(v) + v.cross(z)).transpose();
    }
    const Points defect = Eigen::Map<const Points>(momentum.data(), 27, 3) -
                          transfer(plate, 1, 2).transpose() * impulse;
    for (int k = 0; k < 27; ++k)
        if (k % 9 >= 3)
            check(defect.row(k).cwiseAbs().maxCoeff() <= 1e-10, "jump momentum");
    const auto next = right.trial(3 * step, std::array{d}, convection, limits);
    const auto& v = next.wings()[0];
    check((v.displacement - s.displacement - .5 * step * (s.velocity + v.velocity)).norm() <
                  1e-12 &&
              (v.velocity - s.velocity - .5 * step * (s.acceleration + v.acceleration)).norm() <
                  1e-12 &&
              (next.wake().wings()[0].bound - b.bound -
               .5 * step * (s.circulation_rate + v.circulation_rate))
                      .norm() < 1e-12,
          "event restart did not use trapezoidal rule");
    auto moved = d;
    moved.position.x() += .1;
    rejects<std::invalid_argument>(
        [&] { (void)left.restart(event, std::array{moved}, rates, convection, limits, 1e-10); });
    auto external = drive(0, event);
    rejects<IterationLimit>([&] {
        (void)left.restart(event, std::array{external}, rates, convection, short_run, 1e-10);
    });
    external.external(15, 2) += .125;
    const auto bounded =
        left.restart(event, std::array{external}, rates, convection, limits, 1e-10);
    check((bounded.wings()[0].velocity - left.wings()[0].velocity).norm() < 1e-12 &&
              (bounded.wings()[0].acceleration - left.wings()[0].acceleration).norm() > 1e-4,
          "finite force step created an impulse or failed to update acceleration");
}
} // namespace
int main() {
    initial_wake();
    discontinuity();
    moving_initial_data();
    coupled();
    prescribed();
    initial_acceleration();
}
