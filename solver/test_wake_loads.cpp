// G3 3.2: transient panel forces and work on two independently moving wings.
#include "transfer.hpp"
#include "wake.hpp"

#include <Eigen/Geometry>

#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using namespace uvlas;
using Vec = Eigen::Vector3d;
using Ring = std::array<Vec, 4>;
using Rates = std::array<Eigen::VectorXd, 2>;
constexpr double rho = 1.225;
const Vec wind{13, .25, .75};

void check(bool ok, const char* what) {
    if (!ok)
        throw std::runtime_error(what);
}

template <class F>
void rejects(F f) {
    try {
        f();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error("invalid transient input accepted");
}

struct Surface {
    int nx, ny;
    Points x, gust, velocity;
    Surface(int w, int step) : nx(w + 1), ny(2 - w), x(15, 3), gust(15, 3), velocity(15, 3) {
        for (int i = 0; i <= 2 * nx; ++i)
            for (int j = 0; j <= 2 * ny; ++j) {
                const double a = i / (2. * nx), b = j / (2. * ny);
                const int k = id(i, j);
                x.row(k) << 2 * w + a + .125 * a * (1 - a), .125 * w + b,
                    .5 * w + .0625 * a * b + .03125 * step * b;
                gust.row(k) << .25 * b, .125 * a, .125 * (1 + w + a * b + step);
                velocity.row(k) << .5 * a, .25 * (1 - b), .25 * (w + a + step * b);
            }
    }
    int id(int i, int j) const {
        return i * (2 * ny + 1) + j;
    }
    MovingWing view(std::size_t w) const {
        return {w, {x, nx, ny}, wind, gust, velocity};
    }
    Vec flow(int k) const {
        return wind - velocity.row(k).transpose() + gust.row(k).transpose();
    }
};

struct Pair {
    Surface a, b;
    explicit Pair(int step) : a(0, step), b(1, step) {}
    std::array<MovingWing, 2> views() const {
        return {a.view(9), b.view(4)};
    }
};

struct Loop {
    Ring r;
    double gamma;
};

// Keep all four edges of each ring, including duplicate and opposing filaments.
// The production path merges the signed strengths before computing velocities.
Vec induction(const std::vector<Loop>& loops, const Vec& x, const Vec& a, const Vec& b) {
    Vec v = Vec::Zero();
    for (const auto& loop : loops)
        for (int i = 0; i < 4; ++i) {
            const auto& p = loop.r[i];
            const auto& q = loop.r[(i + 1) % 4];
            if ((a == p && b == q) || (a == q && b == p))
                continue;
            const Vec axis = (q - p).normalized(), r = x - p, s = x - q;
            const double u = axis.dot(r), z = axis.dot(s);
            const Vec offset = r - u * axis;
            if (offset.squaredNorm() < 1e-26 && u * z > 0)
                continue;
            v += loop.gamma * axis.cross(offset) *
                 ((u / r.norm() - z / s.norm()) / (4 * std::numbers::pi * offset.squaredNorm()));
        }
    return v;
}

struct Balance {
    Vec force = Vec::Zero(), moment = Vec::Zero();
    double work = 0;
    void add(const Vec& x, const Vec& variation, const Vec& f) {
        force += f;
        moment += x.cross(f);
        work += variation.dot(f);
    }
};

std::array<int, 4> corners(const Surface& s, int p) {
    const int i = 2 * (p / s.ny), j = 2 * (p % s.ny);
    return {s.id(i, j), s.id(i + 2, j), s.id(i + 2, j + 2), s.id(i, j + 2)};
}

void verify(const Pair& pair, const PrescribedWake& state, const Rates& rates) {
    const auto forces = state.loads(rho, rates);
    const std::array<const Surface*, 2> surfaces{&pair.a, &pair.b};
    std::vector<Loop> loops;
    for (int w : {0, 1}) {
        const auto& s = *surfaces[w];
        const auto& hist = state.wings()[w];
        for (int p : {0, 1}) {
            const auto [a, b, c, d] = corners(s, p);
            loops.push_back({{s.x.row(a), s.x.row(b), s.x.row(c), s.x.row(d)}, hist.bound[p]});
        }
        for (std::size_t k = 0; k < hist.strips.size(); ++k)
            for (int j = 0; j < s.ny; ++j)
                loops.push_back({hist.ring(k, j), hist.strips[k].circulation[j]});
    }
    for (int w : {0, 1}) {
        const auto& s = *surfaces[w];
        const auto& hist = state.wings()[w];
        const Plate plate{1, 1, 1., 1., .02, 1e8, .25, 2700};
        const auto h = transfer(plate, s.nx, s.ny);
        Points delta(h.cols(), 3);
        for (int k = 0; k < delta.rows(); ++k)
            delta.row(k) << .01 * k, .001 * k * k, .0125 * (k % 7);
        const Points dx = h * delta;
        Balance expected, actual;
        for (int p : {0, 1}) {
            const auto ids = corners(s, p);
            const auto [a, b, c, d] = ids;
            const int middle = (a + c) / 2;
            const Vec x = s.x.row(middle);
            const Vec ab = s.x.row(b) - s.x.row(a), ac = s.x.row(c) - s.x.row(a),
                      ad = s.x.row(d) - s.x.row(a);
            const Vec area = .5 * (ab.cross(ac) + ac.cross(ad));
            const Vec fluid = s.flow(middle) + induction(loops, x, x, x);
            check(std::abs(area.normalized().dot(fluid)) < 1e-12, "gust and surface velocity");
            const Vec unsteady = -rho * rates[w][p] * area;
            check((forces[w].row(middle).transpose() - unsteady).norm() < 1e-12,
                  "unsteady pressure");
            expected.add(x, dx.row(middle), unsteady);
            for (int k = 0; k < 4; ++k) {
                const int u = ids[k], v = ids[(k + 1) % 4];
                const Vec start = s.x.row(u), end = s.x.row(v);
                double gamma = hist.bound[p];
                if (k == 1 && p / s.ny == s.nx - 1 && !hist.strips.empty())
                    gamma -= hist.strips.front().circulation[p % s.ny];
                for (double t : {.21132486540518712, .78867513459481288}) {
                    const Vec point = start + t * (end - start);
                    const Vec local = s.flow(u) + t * (s.flow(v) - s.flow(u)) +
                                      induction(loops, point, start, end);
                    const Vec f = (rho * .5 * gamma) * local.cross(end - start);
                    expected.add(point, dx.row(u) + t * (dx.row(v) - dx.row(u)), f);
                }
            }
        }
        for (int k = 0; k < s.x.rows(); ++k)
            actual.add(s.x.row(k), dx.row(k), forces[w].row(k));
        check((actual.force - expected.force).norm() < 1e-11, "force");
        check((actual.moment - expected.moment).norm() < 1e-11, "moment");
        const Points shell = h.transpose() * forces[w];
        const double work = (shell.array() * delta.array()).sum();
        check(std::abs(actual.work - expected.work) < 1e-11 &&
                  std::abs(work - expected.work) < 1e-11,
              "aerodynamic and structural virtual work");
    }
}

void start_from_rest() {
    Pair sample(0);
    auto views = sample.views();
    for (auto& view : views)
        view.wind.setZero();
    for (auto* s : {&sample.a, &sample.b}) {
        s->gust.setZero();
        s->velocity.setZero();
    }
    const PrescribedWake rest(0, views);
    Rates rates{Eigen::VectorXd::Zero(2), Eigen::VectorXd::Zero(2)};
    const auto loads = rest.loads(rho, rates);
    for (int w : {0, 1})
        check(rest.wings()[w].bound.isZero(0) && loads[w].isZero(0), "rest");
    rejects([&] { (void)rest.loads(0, rates); });
    rejects([&] { (void)rest.loads(rho, {}); });
    rates[0][1] = std::numeric_limits<double>::infinity();
    rejects([&] { (void)rest.loads(rho, rates); });
    rates[0].resize(1);
    rejects([&] { (void)rest.loads(rho, rates); });
}
} // namespace

int main() {
    start_from_rest();
    const Pair a(0), b(1), c(2);
    const PrescribedWake start(0, a.views());
    const auto first = start.trial(1. / 64, b.views(), {16, 0, 0});
    const auto second = first.trial(2. / 64, c.views(), {16, 0, 0});
    const Rates rates{Eigen::Vector2d(1.5, -.75), Eigen::Vector2d(-.125, .875)};
    verify(a, start, rates);
    verify(b, first, rates);
    verify(c, second, rates);
}
