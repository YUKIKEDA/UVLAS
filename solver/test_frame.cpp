// G2.3 STR-03 and BC-01. SI, 1 m segments. Direct balance tolerances
// bound assembly roundoff. The flexure test checks the midpoint error law.
#include "frame.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string_view>

namespace {
using namespace uvlas::joints;
constexpr Limits limits{1e-10, 1e-10, 1e-12, 1e-12, 100};
void check(bool condition, const char* text) {
    if (!condition)
        throw std::runtime_error(text);
}
template <class F>
void reject(F operation, std::string_view expected) {
    try {
        operation();
    } catch (const std::exception& e) {
        check(e.what() == expected, "unexpected failure mode");
        return;
    }
    throw std::runtime_error("invalid frame accepted");
}

Frame at(double x) {
    return {{x, 0, 0}, Mat::Identity()};
}
Beam beam(double start, double end) {
    return {{at(start), at(end)}, Six(1000, 500, 500, 60, 40, 40).asDiagonal()};
}
Mount start(std::size_t i) {
    return {{i, End::Start}, Vec::Zero()};
}
Mount finish(std::size_t i) {
    return {{i, End::Finish}, Vec::Zero()};
}

void supported() {
    const std::array beams{beam(0, 1), beam(1, 2)};
    const std::array fixed{Prescribed{start(0).point, at(0)}, Prescribed{finish(1).point, at(2)}};
    const std::array welds{Weld{finish(0), start(1)}};
    const std::array loads{Load{finish(0), 10 * Six::UnitX()}};
    Support base{start(1).point, at(1), Matrix::Zero(), Matrix::Zero(), Six::Zero()};
    base.stiffness(0, 0) = 2000;
    base.damping(0, 0) = 10;
    base.relative_velocity[0] = .2;
    const std::array springs{base};
    const auto result = equilibrate(beams, welds, fixed, springs, loads, limits);
    // (2*EA/L+k)*u = P-c*v, support force = -k*u-c*v.
    check(std::abs(result.current[0].finish.position.x() - 1.002) < 1e-12, "spring displacement");
    for (const auto& reaction : result.prescribed)
        check((reaction + 2 * Six::UnitX()).norm() < 1e-10, "distributed reactions");
    check((result.supports[0] + 6 * Six::UnitX()).norm() < 1e-10, "spring reaction");
    check((result.welds[0] + 8 * Six::UnitX()).norm() < 1e-10, "weld action");
    const std::array external{loads[0], Load{start(1), result.supports[0]},
                              Load{start(0), result.prescribed[0]},
                              Load{finish(1), result.prescribed[1]}};
    const Six cut = section(result.current, external, Vec(1.5, 0, 0), Vec::UnitX(), 0);
    check((cut - 2 * Six::UnitX()).norm() < 1e-10, "fixed-fixed section");
    std::cout << "fixed reactions " << result.prescribed[0][0] << " " << result.prescribed[1][0]
              << " spring " << result.supports[0][0] << " weld " << result.welds[0][0] << '\n';
    auto moved = fixed;
    moved[1].target = at(2.02);
    const auto extension = equilibrate(beams, welds, moved, {}, {}, limits);
    check(std::abs(extension.prescribed[1][0] - 10) < 1e-10, "prescribed motion");
    const std::array duplicate{welds[0], welds[0]};
    reject([&] { (void)equilibrate(beams, duplicate, fixed, {}, loads, limits); },
           "dependent constraints");
    std::array conflicting{Prescribed{finish(0).point, at(1)}, Prescribed{start(1).point, at(1.1)}};
    reject([&] { (void)equilibrate(beams, welds, conflicting, {}, loads, limits); },
           "contradictory supports");
    conflicting[1].target = at(1);
    reject([&] { (void)equilibrate(beams, welds, conflicting, {}, loads, limits); },
           "dependent constraints");
}

void loop() {
    std::array beams{beam(0, 1), beam(0, 1)};
    beams[1].stiffness *= 3;
    const std::array fixed{Prescribed{start(0).point, at(0)}};
    const std::array welds{Weld{start(0), start(1)}, Weld{finish(0), finish(1)}};
    const std::array loads{Load{finish(0), 20 * Six::UnitX()}};
    const auto result = equilibrate(beams, welds, fixed, {}, loads, limits);
    check(std::abs(result.current[0].finish.position.x() - 1.005) < 1e-12,
          "closed loop displacement");
    check((result.prescribed[0] + 20 * Six::UnitX()).norm() < 1e-10, "loop support");
    check((result.welds[1] + 15 * Six::UnitX()).norm() < 1e-10, "loop split");
    check((result.welds[0] - 15 * Six::UnitX()).norm() < 1e-10, "loop return");
    std::cout << "loop reactions " << result.welds[0][0] << " " << result.welds[1][0] << '\n';
    beams[1].stiffness(0, 0) = -1;
    reject([&] { (void)equilibrate(beams, welds, fixed, {}, loads, limits); },
           "invalid section or support stiffness");
}

void bending() {
    constexpr double p = .001;
    for (const std::size_t n : {2U, 8U, 16U}) {
        const auto count = static_cast<double>(n);
        std::vector<Beam> beams;
        std::vector<Weld> welds;
        for (std::size_t i = 0; i < n; ++i) {
            const auto x = static_cast<double>(i);
            beams.push_back(beam(x / count, (x + 1) / count));
            if (i > 0)
                welds.push_back({finish(i - 1), start(i)});
        }
        const std::array fixed{Prescribed{start(0).point, at(0)}};
        const std::array loads{Load{finish(n - 1), p * Six::UnitZ()}};
        const auto result = equilibrate(beams, welds, fixed, {}, loads, limits);
        // Integrating (1-x)^2/EI by midpoints misses 1/(12*n^2*EI).
        const double exact = 1. / 500 + 1. / 120;
        const double computed = result.current.back().finish.position.z() / p;
        check(std::abs(computed - (exact - 1. / (480 * count * count))) < 1e-9,
              "bending and shear");
        const Six expected{0, 0, -p, 0, p * result.current.back().finish.position.x(), 0};
        check((result.prescribed[0] - expected).norm() < 1e-10, "cantilever reaction moment");
        std::cout << "bending " << n << " relative difference " << std::abs(computed / exact - 1)
                  << '\n';
    }
}

// A square loop has two bending load paths and four distinct welded corners.
void square() {
    const auto span = [](Vec x, Vec y) {
        Mat r;
        r.col(0) = y - x;
        r.col(1) = Vec::UnitZ().cross(y - x);
        r.col(2) = Vec::UnitZ();
        return Beam{{{x, r}, {y, r}}, beam(0, 1).stiffness};
    };
    const Vec a = Vec::Zero(), b = Vec::UnitX(), c{1, 1, 0}, d = Vec::UnitY();
    const std::array beams{span(a, b), span(b, c), span(c, d), span(d, a)};
    const std::array fixed{Prescribed{start(0).point, at(0)}};
    const std::array welds{Weld{finish(0), start(1)}, Weld{finish(1), start(2)},
                           Weld{finish(2), start(3)}, Weld{finish(3), start(0)}};
    const std::array loads{Load{finish(1), Six::UnitZ()}};
    const auto result = equilibrate(beams, welds, fixed, {}, loads, limits);
    const auto& point = result.current[1].finish.position;
    check(point.z() > 0 && std::abs(point.x() - point.y()) < 1e-10, "square symmetry");
    check((result.prescribed[0] - Six{0, 0, -1, -point.y(), point.x(), 0}).norm() < 1e-9,
          "square balance");
    check(std::abs(result.welds[1][2] + .5) < 1e-10, "square load paths");
    std::cout << "square load split " << result.welds[1][2] << "\n";
}
void twist() {
    const std::array beams{beam(0, 1), beam(1, 2)};
    const std::array fixed{Prescribed{start(0).point, at(0)}};
    const std::array welds{Weld{finish(0), start(1)}};
    const std::array loads{Load{finish(1), 54 * Six::Unit(3)}};
    const auto result = equilibrate(beams, welds, fixed, {}, loads, limits);
    const Mat expected = Eigen::AngleAxisd(1.8, Vec::UnitX()).toRotationMatrix();
    check((result.current[1].finish.axes - expected).norm() < 1e-11, "large twist");
    check((result.prescribed[0] + loads[0].wrench).norm() < 1e-10, "torsion reaction");
    check((result.welds[0] - loads[0].wrench).norm() < 1e-10, "torsion weld");
    std::cout << "tip twist 1.8 rad, moment " << result.welds[0][3] << '\n';
}
void differential() {
    auto member = beam(0, 1);
    member.stiffness(0, 4) = member.stiffness(4, 0) = 3.;
    const Member trial{advance(at(0), Six{0, 0, 0, .1, -.2, .3}),
                       advance(at(1), Six{.02, .1, .03, -.3, .1, -.15})};
    const auto response = beam_response(member, trial);
    using Delta = Eigen::Vector<double, 12>;
    const auto energy = [&](const Delta& d) {
        return beam_response(
                   member, {advance(trial.start, d.head<6>()), advance(trial.finish, d.tail<6>())})
            .energy;
    };
    double first = 0, second = 0;
    for (int i = 0; i < 12; ++i) {
        const Delta a = Delta::Unit(i);
        const double h = 1e-5, k = 1e-4;
        first = std::max(
            first, std::abs((energy(h * a) - energy(-h * a)) / (2 * h) - response.internal[i]));
        for (int j = 0; j < 12; ++j) {
            const Delta b = Delta::Unit(j);
            const double diff = energy(k * (a + b)) - energy(k * (a - b)) - energy(k * (b - a)) +
                                energy(-k * (a + b));
            second = std::max(second, std::abs(diff / (4 * k * k) - response.tangent(i, j)));
        }
    }
    std::cout << "gradient " << first << " Hessian " << second << '\n';
    // Absolute errors for stiffness up to 1e3: O(k^2) plus eps/k^2.
    check(first < 1e-6 && second < 1e-4, "material and geometric tangent");
}
} // namespace

int main() {
    try {
        differential();
        supported();
        loop();
        twist();
        square();
        bending();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
