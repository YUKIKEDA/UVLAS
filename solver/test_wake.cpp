// G3 3.1: prescribed convection, two distinct moving wings.
#include "wake.hpp"

#include <Eigen/Geometry>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace {
using namespace uvlas;
using Vec = Eigen::Vector3d;
using Ring = std::array<Vec, 4>;
constexpr double dt = 1. / 64;
const Vec speed{16, 0, 0};

void check(bool ok, const char* what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <class F>
void rejected(F f) {
    try {
        f();
    } catch (const std::logic_error&) {
        return;
    }
    throw std::runtime_error("invalid wake accepted");
}

// Two chordwise panels distinguish the old TE strength from the LE value.
// The tip displacement changes quadratically in time and reverses on wing B.
Vec point(int w, double i, double j, int n) {
    return {2. * w + (.5 - .125 * w) * i, .125 * w + (.5 - .125 * w) * j,
            .5 * w + (1 - 2 * w) * (1 + j) * i * n * n / 2048.};
}
Ring panel(int w, int i, int j, int n) {
    return {point(w, i, j, n), point(w, i + 1, j, n), point(w, i + 1, j + 1, n),
            point(w, i, j + 1, n)};
}

struct Sample {
    std::array<Points, 2> grid, flow, gust;
    explicit Sample(int n) {
        for (int w : {0, 1}) {
            grid[w].resize(25, 3);
            flow[w] = Points::Zero(25, 3);
            gust[w] = Points::Zero(25, 3);
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j)
                    grid[w].row(5 * i + j) = point(w, i * .5, j * .5, n);
            for (int i = 0; i < 5; ++i)
                for (int j = 0; j < 5; ++j)
                    flow[w](5 * i + j, 2) = (1 - 2 * w) * (1 + .5 * j) * (.5 * i) * n / 16.;
        }
    }
    std::array<MovingWing, 2> wings() const {
        return {MovingWing{12, {grid[0], 2, 2}, {16, 0, 1}, gust[0], flow[0]},
                MovingWing{7, {grid[1], 2, 2}, {16, 0, 1}, gust[1], flow[1]}};
    }
};

// Independent finite-wire expression in axial distance and perpendicular offset.
Vec wire(const Vec& a, const Vec& b, const Vec& x) {
    const Vec axis = (b - a).normalized();
    const double u = axis.dot(x - a), v = axis.dot(x - b);
    const Vec h = x - a - axis * u;
    if (h.squaredNorm() == 0 && u * v > 0)
        return Vec::Zero();
    return axis.cross(h) *
           ((u / (x - a).norm() - v / (x - b).norm()) / (4 * std::numbers::pi * h.squaredNorm()));
}
Vec loop(const Ring& ring, const Vec& x) {
    Vec value = Vec::Zero();
    for (int k = 0; k < 4; ++k)
        value += wire(ring[k], ring[(k + 1) % 4], x);
    return value;
}

void verify(const std::vector<PrescribedWake>& accepted, int n) {
    const auto& state = accepted.at(n);
    check(state.time() == dt * n && state.wings().size() == 2, "time or wing count");
    for (int w : {0, 1}) {
        const auto& wing = state.wings()[w];
        check(wing.id == (w ? 7u : 12u) && wing.strips.size() == static_cast<std::size_t>(n),
              "wing or age");
        check(wing.residual < 1e-12, "normal velocity residual");
        for (int j = 0; j <= 2; ++j)
            check(wing.trailing.row(j).transpose() == point(w, 2, j, n), "current TE");
        for (int k = 0; k < n; ++k) {
            const auto& strip = wing.strips[k];
            const int old = n - k - 1;
            check(strip.release_time == dt * (old + 1), "release time");
            for (int j : {0, 1}) {
                check(strip.circulation[j] == accepted.at(old).wings()[w].bound[2 + j],
                      "release circulation");
                const Vec step{.25, 0, 0};
                const Ring expected{point(w, 2, j, old + 1) + k * step,
                                    point(w, 2, j, old) + (k + 1) * step,
                                    point(w, 2, j + 1, old) + (k + 1) * step,
                                    point(w, 2, j + 1, old + 1) + k * step};
                const auto r = wing.ring(k, j);
                check(r == expected, "advected TE or ring orientation");
                if (k == 0) {
                    const Vec x = point(w, 1.5, j + .5, n);
                    const auto p = panel(w, 1, j, n);
                    const Vec a = wire(p[1], p[2], x), b = wire(r[3], r[0], x);
                    check((a + b).norm() < 1e-12, "equal circulation does not cancel at TE");
                    const double g = wing.bound[2 + j], h = strip.circulation[j];
                    check(std::abs(g - h) > 1e-6 && (g * a + h * b - (g - h) * a).norm() < 1e-12,
                          "unsteady TE jump");
                }
            }
        }
        // Re-evaluate the full boundary condition using a separate wire integral,
        // a centered time difference and tangents at the collocation point.
        for (int i : {0, 1})
            for (int j : {0, 1}) {
                const auto p = panel(w, i, j, n);
                const Vec normal =
                    (p[1] - p[0] + p[2] - p[3]).cross(p[3] - p[0] + p[2] - p[1]).normalized();
                const Vec x = point(w, i + .5, j + .5, n);
                Vec v =
                    Vec{16, 0, 1} -
                    (point(w, i + .5, j + .5, n + 1) - point(w, i + .5, j + .5, n - 1)) / (2 * dt);
                for (int s : {0, 1}) {
                    const auto& source = state.wings()[s];
                    for (int q : {0, 1}) {
                        for (int l : {0, 1})
                            v += source.bound[2 * l + q] * loop(panel(s, l, q, n), x);
                        for (int k = 0; k < n; ++k)
                            v += source.strips[k].circulation[q] * loop(source.ring(k, q), x);
                    }
                }
                check(std::abs(normal.dot(v)) < 1e-12, "independent no-penetration check");
            }
    }
}

void advance() {
    std::vector<PrescribedWake> accepted;
    accepted.emplace_back(0., Sample(0).wings());
    verify(accepted, 0);
    for (int n : {1, 2}) {
        const auto copy = accepted.back();
        const auto& parent = accepted.back();
        const Sample next(n);
        const auto views = next.wings();
        const auto discarded = parent.trial(n * dt, views, 2 * speed);
        check(parent == copy && discarded.time() > parent.time(), "trial changed parent");
        rejected([&] { (void)parent.trial(parent.time(), views, speed); });
        rejected([&] {
            (void)parent.trial(n * dt, views,
                               Vec::Constant(std::numeric_limits<double>::infinity()));
        });
        auto changed = views;
        changed[1].id = 12;
        rejected([&] { (void)parent.trial(n * dt, changed, speed); });
        changed[1].id = 9;
        rejected([&] { (void)parent.trial(n * dt, changed, speed); });
        rejected([&] { (void)parent.trial(n * dt, Sample(n - 1).wings(), Vec::Zero()); });
        check(parent == copy, "failed step changed parent");
        auto retry = parent.trial(n * dt, views, speed);
        check(retry == copy.trial(n * dt, views, speed) && parent == copy, "rollback or retry");
        accepted.push_back(std::move(retry));
        verify(accepted, n);
    }
}
void changing_step() {
    const Sample fixed(0);
    const PrescribedWake start(1., fixed.wings());
    const auto first = start.trial(1. + dt, fixed.wings(), {16, 2, 0});
    const auto second = first.trial(1. + 3 * dt, fixed.wings(), {4, 0, -1});
    for (int w : {0, 1}) {
        const auto& strips = second.wings()[w].strips;
        check(strips.size() == 2 && strips[0].release_time == 1. + 3 * dt &&
                  strips[1].release_time == 1. + dt,
              "nonuniform release times");
        for (int j = 0; j < 3; ++j) {
            const Vec x = point(w, 2, j, 0);
            check(strips[0].downstream.row(j).transpose() == x + Vec{.125, 0, -.03125} &&
                      strips[1].downstream.row(j).transpose() == x + Vec{.375, .03125, -.03125},
                  "nonuniform convection");
        }
    }
    Sample invalid(0);
    invalid.flow[1].resize(3, 3);
    rejected([&] { (void)first.trial(1. + 3 * dt, invalid.wings(), speed); });
    invalid.flow[1] = Points::Zero(25, 3);
    invalid.flow[1](1, 2) = std::numeric_limits<double>::quiet_NaN();
    rejected([&] { (void)first.trial(1. + 3 * dt, invalid.wings(), speed); });
}
} // namespace

int main() {
    changing_step();
    advance();
}
