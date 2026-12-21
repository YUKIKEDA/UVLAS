// G2.3 STR-03, STR-04, BC-01. SI; unit-scale fixtures use 1e-12 absolute
// tolerance for direct arithmetic. Central differences use h^2 + eps/h^p.
#include "joints.hpp"

#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace {
using namespace uvlas::joints;
using Pair = std::array<Member, 2>;
using Twelve = Eigen::Vector<double, 12>;

void check(bool ok, const char* what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <typename F>
void reject(F operation) {
    try {
        operation();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("invalid input accepted");
}

Mat axes() {
    Mat r;
    r << 0, -1, 0, 1, 0, 0, 0, 0, 1;
    return r;
}

Pair members() {
    const Member spar{{{0, 0, 0}, axes()}, {{0, 2, 0}, axes()}};
    const Member rib{{{0, 2, .2}, Mat::Identity()}, {{1, 2, .2}, Mat::Identity()}};
    return {spar, rib};
}

Weld connection() {
    return {{{0, End::Finish}, {0, 0, .2}}, {{1, End::Start}, Vec::Zero()}};
}

void beam() {
    const Gradient initial{axes(), Vec::UnitY(), Mat::Zero()};
    Mat k;
    k << 0, -3, 2, 3, 0, -1, -2, 1, 0;
    const Mat q = Eigen::AngleAxisd(.87, Vec::UnitX()).toRotationMatrix();
    const Mat a = q * axes();
    const Gradient rotated{a, q * Vec::UnitY(), Mat::Zero()};
    check(strain(initial, rotated).norm() < 1e-12, "rigid beam");
    const Gradient bent{a, a * Vec(1.01, .02, -.03), a * k};
    check((strain(initial, bent) - Six{.01, .02, -.03, 1, 2, 3}).norm() < 1e-12, "beam strain");
    check(strain(bent, bent).norm() == 0, "initial curvature");
    reject([&] { (void)strain(initial, {a, Vec::Zero(), a}); });
}

void balance() {
    const auto model = members();
    const Mount fixed{{0, End::Start}, Vec::Zero()};
    const std::array joints{connection()};
    const Mount tip{{1, End::Finish}, {.1, -.2, .3}};
    const Six applied{2, 0, -30, 0, 4, 0};
    const std::array loads{Load{tip, applied}};
    const auto result = recover(model, joints, fixed, loads, 1e-12);
    const Six support{-2, 0, 30, 54, -38, 3.6};
    const Six joint{2, 0, -30, 6, 37.6, .4};
    check((result.support - support).norm() < 1e-12, "support");
    check((result.welds.front() - joint).norm() < 1e-12, "weld action");
    const std::array both{loads.front(), Load{fixed, result.support}};
    const Vec origin{0, 1, 0};
    const Six expected{-2, 0, 30, 24, -38, 1.6};
    const Six cut = section(model, both, origin, Vec::UnitY(), 0);
    check((cut - expected).norm() < 1e-12, "section");
    check((section(model, both, origin, -Vec::UnitY(), 0) + cut).norm() < 1e-12, "section normal");
    const std::array reversed{Weld{joints[0].right, joints[0].left}};
    check((recover(model, reversed, fixed, loads, 0).welds.front() + joint).norm() < 1e-12, "side");
    for (const bool left : {true, false}) {
        auto changed = joints;
        (left ? changed[0].left : changed[0].right).point.end = left ? End::Start : End::Finish;
        reject([&] { (void)recover(model, changed, fixed, loads, 1e-12); });
    }
    reject([&] { (void)recover(model, {}, fixed, loads, 0); });
    reject([&] { (void)section(model, both, Vec::Zero(), Vec::UnitY(), 0); });
    reject([&] { (void)section(model, both, origin, Vec::Zero(), 0); });
    auto bad = fixed;
    bad.point.member = model.size();
    reject([&] { (void)recover(model, joints, bad, loads, 0); });
    const Six motion{1, 2, 3, .2, .7, -.1};
    const Six load = pull_back(model[1].finish, tip.offset, applied);
    // omega cross offset = (.19, -.07, -.11)
    check(std::abs(motion.dot(load) - (2 * 1.19 - 30 * 2.89 + 4 * .7)) < 1e-12, "eccentric work");
    std::cout << "support " << result.support.transpose() << " section " << cut.transpose() << '\n';
}

void attachments() {
    // A 2 cm shell and a 4 cm shell with opposed thickness axes overlap
    // from z=-.01 to +.01. Both have x=1+z^2, y=2, z=z.
    Mat thin, thick;
    thin << 1, 2, 0, 0, 0, .01, .0001, 0, 0;
    thick << 1, 2, 0, 0, 0, -.02, .0004, 0, 0;
    const Mat a = trace_map({-1, 1}, .02);
    const Mat b = trace_map({.5, -.5}, .02);
    check((a * thin - b * thick).norm() < 1e-12, "common physical thickness");
    // Integrate against the three polynomials independently by a
    // five-point rule (Boole, exact through degree five).
    Mat expected = Mat::Zero();
    constexpr std::array weights{7., 32., 12., 32., 7.};
    for (std::size_t i = 0; i < weights.size(); ++i) {
        const double t = static_cast<double>(i) / 2 - 1;
        const Vec pos{1 + .0001 * t * t, 2, .01 * t};
        expected += (.02 * weights[i] / 90) * Vec(1, t, (3 * t * t - 1) / 2) * pos.transpose();
    }
    check((expected - a * thin).norm() < 1e-12, "integrated trace");
    check((a * thin - a * thick).norm() > 1e-5, "unequal thickness sensitivity");
    reject([] { (void)trace_map({1, 1}, 1); });
    const Vec force{1, 2, 3};
    const Frame beam{{1.000025, 1, .005}, axes()};
    const auto tied = attach(thin, .5, beam, Vec::UnitX(), force);
    check(tied.gap.norm() < 1e-12, "eccentric shell mount");
    const Eigen::Vector<double, 15> dual = tied.jacobian.transpose() * force;
    Eigen::Vector<double, 15> analytic;
    analytic << force, force / 2, force / 4, -force, Vec(-3, 0, 1);
    check((dual - analytic).norm() < 1e-12, "shell force and moment");
    const Vec axis{1, 0, 0};
    check(std::abs(axis.dot(tied.rotational_tangent * axis) - 2) < 1e-12, "mount tangent");
    reject([&] { (void)attach(thin, 1.1, beam, Vec::UnitX(), force); });
}
void rigid_body() {
    const auto f = members()[0].finish;
    const Body mass{3, {2, -1, 0}, Vec(2, 3, 4).asDiagonal()};
    const Vec omega{1, 0, 2};
    const Six acceleration{1, 2, 3, 0, 1, 0};
    const auto body = inertia(f, mass, omega, acceleration);
    // Global r=(1,2,0), I=diag(3,2,4), alpha x r=(0,0,-1),
    // omega x (omega x r)=(-4,-10,2), omega x I omega=(0,-2,0).
    const Six expected{-9, -24, 12, 24, -12, -6};
    check((body.required - expected).norm() < 1e-12, "inertia and gyroscopic torque");
    const Six velocity{1, 2, 3, 1, 0, 2};
    // v_G=(-3,4,5), omega.I.omega=19
    check(std::abs(velocity.dot(body.mass * velocity) - 169) < 1e-12, "kinetic energy");
    const auto point = inertia(f, {3, mass.center, Mat::Zero()}, Vec::Zero(), acceleration);
    check((point.required - Six{3, 6, 6, 12, -6, 0}).norm() < 1e-12, "point mass");
    reject([&] {
        (void)inertia(f, {1, Vec::Zero(), Vec(1, 1, 3).asDiagonal()}, omega, acceleration);
    });
}

void constraints() {
    const auto ref = members();
    const auto pair = connection();
    const Six lambda{2, 3, 4, 5, 6, 7};
    auto current = ref;
    const Mat rot = Eigen::AngleAxisd(.85, Vec::UnitX()).toRotationMatrix();
    for (auto* f : {&current[0].finish, &current[1].start}) {
        f->position = rot * f->position + Vec(1, 2, 3);
        f->axes = rot * f->axes;
    }
    const auto exact = weld(ref, current, pair, lambda, 0);
    check(exact.gap.norm() < 1e-12, "relative rotation or offset");
    const Twelve dual = exact.jacobian.transpose() * lambda;
    check((dual.head<6>() - pull_back(current[0].finish, pair.left.offset, lambda)).norm() <
                  1e-12 &&
              (dual.tail<6>() + lambda).norm() < 1e-12,
          "constraint dual");
    current[0].finish = advance(current[0].finish, Six{.2, .1, 0, .4, .1, -.3});
    const auto state = weld(ref, current, pair, lambda, 0);
    const auto gap = [&](const Twelve& step) {
        auto trial = current;
        trial[0].finish = advance(current[0].finish, step.head<6>());
        trial[1].start = advance(current[1].start, step.tail<6>());
        return weld(ref, trial, pair, lambda, 0).gap;
    };
    double first = 0, second = 0;
    const double h = 1e-5, k = 1e-4;
    for (int i = 0; i < 12; ++i) {
        const Twelve a = Twelve::Unit(i);
        const Six fd = (gap(h * a) - gap(-h * a)) / (2 * h);
        first = std::max(first, (fd - state.jacobian.col(i)).norm());
        for (int j = 0; j < 12; ++j) {
            const Twelve b = Twelve::Unit(j);
            const Six diff =
                gap(k * (a + b)) - gap(k * (a - b)) - gap(k * (b - a)) + gap(-k * (a + b));
            second =
                std::max(second, std::abs(lambda.dot(diff) / (4 * k * k) - state.tangent(i, j)));
        }
    }
    std::cout << "max jacobian error " << first << " max Hessian error " << second << '\n';
    check(first < 1e-9 && second < 1e-6, "weld derivatives");
    current[0].finish.axes = -axes();
    reject([&] { (void)weld(ref, current, pair, lambda, 0); });
}
} // namespace

int main() {
    try {
        beam();
        balance();
        rigid_body();
        attachments();
        constraints();
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
