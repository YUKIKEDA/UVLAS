#include "coupled/startup.hpp"

#include <boost/math/quadrature/gauss.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <numbers>

namespace {
using namespace uvlas::coupled;
using uvlas::numeric::Code;
constexpr StartupLimits limits{4, 12};
Matrix scalar(double x) {
    return Matrix::Constant(1, 1, x);
}
Vector single(double x) {
    return Vector::Constant(1, x);
}
StartupBlock block() {
    StartupBlock b;
    b.mass = Matrix::Zero(2, 2);
    b.mass.diagonal() << 2, 4;
    b.noncirculatory = Matrix(2, 1);
    b.noncirculatory << -3, 1;
    b.constraint = Matrix::Ones(1, 2);
    b.velocity_derivative = Matrix(1, 2);
    b.velocity_derivative << -1, 2;
    b.bound = scalar(2);
    b.applied = Vector(2);
    b.applied << 9, 2;
    b.direct = single(1);
    b.constraint_rhs = single(3);
    b.circulation = b.nonpenetration = b.position_error = b.velocity_error = single(0);
    return b;
}
Scales units() {
    return {Vector::Constant(2, 4), single(2), single(3), single(4), single(5), single(6)};
}
void verify(const StartupSolution& solution, double rate, double d) {
    // Eliminate a2=3-a1 and lambda by subtracting the two structural
    // equations: 6*a1+4*gamma'=19. The air equation gives 3*a1=6+d+A*gamma'.
    const double gamma = (7 - 2 * d) / (2 * rate + 4);
    const double a = (6 + d + rate * gamma) / 3;
    REQUIRE(std::abs(solution.rate_operator(0, 0) - rate) < 1e-13);
    REQUIRE(std::abs(solution.known_rate[0] - d) < 1e-13);
    REQUIRE(std::abs(solution.acceleration[0] - a) < 1e-13);
    REQUIRE(std::abs(solution.acceleration[1] - (3 - a)) < 1e-13);
    REQUIRE(std::abs(solution.circulation_rate[0] - gamma) < 1e-13);
    REQUIRE(std::abs(solution.reaction[0] - (9 - 2 * a - 3 * gamma)) < 1e-13);
    REQUIRE(solution.scaled_force_error.isZero(1e-13));
    REQUIRE(solution.scaled_flow_rate_error.isZero(1e-13));
    REQUIRE(solution.scaled_acceleration_error.isZero(1e-13));
}
void reject(const uvlas::numeric::Result<StartupSolution>& result, Code code) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
TEST_CASE("J1 compatible empty wake includes fluid inertia and support reaction",
          "[J1-D03][TM-01]") {
    auto b = block();
    auto x = solve_startup(b, units(), EmptyWake{}, Prescribed{}, limits);
    REQUIRE(x);
    REQUIRE(x->source == Source::Empty);
    verify(*x, 2, 1);
    auto y = solve_startup(b, units(), EmptyWake{}, Free{}, limits);
    REQUIRE(y);
    verify(*y, 2, 1);
    // Unconstrained heave: M=2, H=-3, B=-1, A=2. The added mass is 3/2.
    StartupBlock heave{scalar(2), scalar(-3), Matrix(0, 1), scalar(-1), scalar(2), single(7),
                       single(0), {},         single(0),    single(0),  {},        {}};
    const Scales s{single(1), single(1), {}, single(1), {}, {}};
    auto u = solve_startup(heave, s, EmptyWake{}, Prescribed{}, limits);
    REQUIRE(u);
    REQUIRE(std::abs(u->acceleration[0] - 2) < 1e-13);
    REQUIRE(std::abs(u->circulation_rate[0] - 1) < 1e-13);
    REQUIRE(std::abs(u->acceleration[0] - 3.5) > 1); // one structural pass
    REQUIRE(u->reaction.size() == 0);
    auto empty = solve_startup({}, {}, EmptyWake{}, Free{}, {0, 0});
    REQUIRE(empty);
    REQUIRE(empty->acceleration.size() == 0);
}
AgeWindow window(bool uniform) {
    AgeWindow w;
    w.ages = Vector(4);
    w.ages << 0, 1, uniform ? 2. : 3., uniform ? 3. : 4.;
    w.position = Matrix::Zero(3, 4);
    w.strength = Matrix::Zero(1, 4);
    for (Eigen::Index i = 0; i < 4; ++i) {
        double t = w.ages[i];
        w.position(0, i) = t + t * t;
        w.strength(0, i) = 4 + 2 * t + t * t;
    }
    w.position_derivative = Matrix::Zero(1, 9);
    w.strength_derivative = Matrix::Ones(1, 3);
    for (Eigen::Index i = 0; i < 3; ++i)
        w.position_derivative(0, i * 3) = 2;
    w.front = scalar(1);
    w.trace = {{0, 1}};
    w.max_step_ratio = 2;
    return w;
}
TEST_CASE("J1 fixed-age rates include tail transport, trace and known or induced flow",
          "[J1-D03][TM-01]") {
    auto b = block();
    b.circulation[0] = 4;
    for (bool uniform : {false, true}) {
        auto w = window(uniform);
        Vector v = Vector::Zero(9);
        double d = 1;
        for (Eigen::Index i = 1; i <= 3; ++i) {
            double t = w.ages[i];
            v[3 * (i - 1)] = 1 + 2 * t;
            d -= 2 + 2 * t;
        }
        auto preset = solve_startup(b, units(), w, Prescribed{v}, limits);
        REQUIRE(preset);
        REQUIRE(preset->policy == Policy::Prescribed);
        REQUIRE(preset->source == Source::Age);
        verify(*preset, 3, d);
        v[6] += 1.5;
        auto free = solve_startup(b, units(), w, Free{v}, limits);
        REQUIRE(free);
        REQUIRE(free->policy == Policy::Free);
        verify(*free, 3, d + 3);
        REQUIRE(b.circulation[0] == 4);
        REQUIRE(w.strength(0, 0) == 4);
    }
}
TEST_CASE("J1 old material line detaches and the newborn strip contributes a weak flux",
          "[J1-D03][TM-01]") {
    auto b = block();
    b.circulation[0] = 2;
    GrowingWake wake{Matrix::Zero(1, 6),
                     {{{0, 0, .75}, {0, 1, 0}, {1, 0, 0}, {0, 0, 1}, {0, 1}, 1, 0}}};
    wake.position_derivative(0, 0) = 2;
    wake.position_derivative(0, 3) = -1;
    Vector velocity = Vector::Zero(9);
    velocity[0] = 3;
    velocity[3] = 2;
    velocity[6] = 3;
    // Old material contribution 2*3-2. At a normal offset 3/4 with
    // unit radius, the weak kernel eigenvalue is -1/(2*pi*(5/4)^3).
    const double eigenvalue = -32 / (125 * std::numbers::pi);
    auto x = solve_startup(b, units(), wake, Free{velocity}, limits);
    REQUIRE(x);
    REQUIRE(x->source == Source::Material);
    verify(*x, 2, 5 + 4 * eigenvalue);
    velocity[6] = 1;
    auto y = solve_startup(b, units(), wake, Prescribed{velocity}, limits);
    REQUIRE(y);
    verify(*y, 2, 5);
    REQUIRE(std::abs(x->circulation_rate[0] - y->circulation_rate[0]) > .05);
    // Reversing the integration edge reverses the newborn flux only.
    velocity[6] = 3;
    wake.boundary[0].weighted_edge[1] = -1;
    auto z = solve_startup(b, units(), wake, Free{velocity}, limits);
    REQUIRE(z);
    verify(*z, 2, 5 - 4 * eigenvalue);
}
TEST_CASE("J1 fixed-age acceleration and circulation rate converge at second order",
          "[J1-D03][TM-01]") {
    auto b = block();
    b.circulation[0] = -4;
    double last = 0;
    for (Eigen::Index n : {8, 16, 32, 64}) {
        AgeWindow w;
        w.ages = Vector::LinSpaced(n + 1, 0., 1.);
        w.position = Matrix::Zero(3, n + 1);
        w.strength = Matrix::Zero(1, n + 1);
        w.position_derivative = Matrix::Zero(1, 3 * n);
        w.strength_derivative = Matrix::Zero(1, n);
        w.position_derivative(0, 3 * n - 3) = 2;
        w.strength_derivative(0, n - 1) = 1;
        w.front = scalar(-1);
        w.trace = {{0, -1}};
        w.max_step_ratio = 1;
        Vector v = Vector::Zero(3 * n);
        for (Eigen::Index i = 0; i <= n; ++i) {
            const double t = w.ages[i];
            w.position(0, i) = t * t * t;
            w.strength(0, i) = 4 + t * t * t;
            if (i > 0)
                v[3 * i - 3] = 3 * t * t;
        }
        auto x = solve_startup(b, units(), w, Free{v}, {4, 4 * n});
        REQUIRE(x);
        // Exact tail derivatives: Xdot=0, mudot=-3. With cubic data the
        // one-sided three-point approximation misses 2 h^2 in each derivative.
        const double h = 1. / static_cast<double>(n);
        verify(*x, 3, -2 + 6 * h * h);
        const double error = std::abs(x->circulation_rate[0] - 1.1) +
                             std::abs(x->acceleration[0] - (4 + 3 * 1.1) / 3);
        if (last > 0)
            REQUIRE(std::abs(last / error - 4) < 1e-9);
        last = error;
    }
}
TEST_CASE("J1 weak flux agrees with a shrinking finite rectangular wake contour",
          "[J1-D03][TM-01]") {
    using Rule = boost::math::quadrature::gauss<double, 16>;
    auto b = block();
    b.circulation[0] = 2;
    GrowingWake wake{Matrix::Zero(1, 6), {}};
    Vector v = Vector::Zero(6 + 3 * 16);
    v[0] = v[3] = 1;
    for (std::size_t i = 0; i < 16; ++i) {
        const double y = (i < 8 ? -.5 : .5) * Rule::abscissa()[i % 8];
        const double w = .5 * Rule::weights()[i % 8];
        wake.boundary.push_back({{0, -y, .75}, {0, w, 0}, {0, 0, 0}, {0, 0, 1}, {0, 1}, 1, 0});
        v[6 + static_cast<Eigen::Index>(3 * i)] = 1;
    }
    auto x = solve_startup(b, units(), wake, Prescribed{v}, {4, 54});
    REQUIRE(x);
    const double flux = x->known_rate[0] - 1;
    // Integrate the four constant vortex segments analytically, then
    // divide their induced normal velocity by the finite strip width.
    auto contour = [](double width) {
        const double q = 1 + .75 * .75;
        return -2 * (1 / (q + .25) + 1 / (q + width * width)) /
               (4 * std::numbers::pi * std::sqrt(q + .25 + width * width));
    };
    REQUIRE(std::abs(flux - contour(0)) < 1e-13);
    double previous = 0;
    for (double h : {.02, .01, .005, .0025}) {
        const double delta = std::abs(flux - contour(h));
        if (previous > 0)
            REQUIRE(std::abs(previous / delta - 4) < .002);
        previous = delta;
    }
}
TEST_CASE("J1 rejects incompatible snapshots, singular constraints and invalid transport",
          "[J1-D03][N4-05]") {
    auto b = block();
    for (auto field : {&StartupBlock::position_error, &StartupBlock::velocity_error,
                       &StartupBlock::nonpenetration, &StartupBlock::circulation}) {
        auto invalid = b;
        (invalid.*field)[0] = 1e-8;
        reject(solve_startup(invalid, units(), EmptyWake{}, Free{}, limits), Code::InvalidInput);
    }
    auto s = units();
    s.force[0] = 0;
    reject(solve_startup(b, s, EmptyWake{}, Free{}, limits), Code::InvalidInput);
    auto rank = b;
    rank.constraint.setZero();
    reject(solve_startup(rank, units(), EmptyWake{}, Free{}, limits), Code::FactorizationFailed);
    b.circulation[0] = 4;
    auto w = window(false);
    const Free free{Vector::Zero(9)};
    reject(solve_startup(b, units(), w, free, {4, 11}), Code::ResourceExceeded);
    w.max_step_ratio = 1;
    reject(solve_startup(b, units(), w, free, limits), Code::Unsupported);
    w.ages[1] = 0;
    reject(solve_startup(b, units(), w, free, limits), Code::InvalidInput);
    w.ages.resize(2);
    reject(solve_startup(b, units(), w, free, limits), Code::InvalidInput);
    auto malformed = window(true);
    malformed.trace[0].sign = -1;
    reject(solve_startup(b, units(), malformed, free, limits), Code::InvalidInput);
    malformed.trace[0].sign = 1;
    malformed.front.resize(2, 1);
    reject(solve_startup(b, units(), malformed, free, limits), Code::InvalidInput);
    auto invalid = b;
    invalid.direct[0] = std::numeric_limits<double>::infinity();
    reject(solve_startup(invalid, units(), EmptyWake{}, Free{}, limits), Code::Nonfinite);
    std::stop_source source;
    source.request_stop();
    reject(solve_startup(b, units(), EmptyWake{}, Free{}, limits, source.get_token()),
           Code::Cancelled);
    reject(solve_startup(b, units(), EmptyWake{}, Free{}, {3, 12}), Code::ResourceExceeded);
    REQUIRE(b.constraint.isOnes());
    REQUIRE(b.nonpenetration.isZero());
}
} // namespace
