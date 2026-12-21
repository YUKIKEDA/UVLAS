#include "initial_flow.hpp"

#include <Eigen/Geometry>

#include <cmath>
#include <numbers>
#include <stdexcept>

namespace uvlas {
namespace {
using Vec = Eigen::Vector3d;
using Ring = std::array<Vec, 4>;
using Index = Eigen::Index;
struct MovingRing {
    Ring x, velocity;
    double gamma;
};

struct Field {
    Vec velocity, rate = Vec::Zero();
};

// Differentiate the finite filament, including the zero-length lateral
// edges of the strip born at t=0+. The target stays off the filament.
void add(Field& field, const Vec& a, const Vec& b, const Vec& da, const Vec& db, double gamma) {
    const double r = a.norm(), s = b.norm(), dot = a.dot(b);
    if (!(r > 0 && s > 0))
        throw std::domain_error("target at vortex endpoint");
    const Vec c = a.cross(b), dc = da.cross(b) + a.cross(db);
    const double dr = a.dot(da) / r, ds = b.dot(db) / s, ddot = da.dot(b) + a.dot(db);
    const double product = r * s, dproduct = dr * s + r * ds;
    double sum = product + dot, dsum = dproduct + ddot;
    if (dot < 0) {
        sum = c.squaredNorm() / (product - dot);
        dsum = (2 * c.dot(dc) - sum * (dproduct - ddot)) / (product - dot);
    }
    if (!(sum > 0))
        throw std::domain_error("singular initial wake");
    const double scale = gamma * (r + s) / (4 * std::numbers::pi * product * sum);
    field.velocity += scale * c;
    field.rate += scale * (dc + c * ((dr + ds) / (r + s) - dproduct / product - dsum / sum));
}

Ring corners(const Points& x, Index a, Index stride) {
    return {x.row(a), x.row(a + 2 * stride), x.row(a + 2 * stride + 2), x.row(a + 2)};
}

std::vector<MovingRing> sources(std::span<const MovingWing> views, const PrescribedWake& wake,
                                const Vec& u) {
    std::vector<MovingRing> rings;
    for (std::size_t w = 0; w < views.size(); ++w) {
        const auto& s = wake.wings()[w];
        const auto& v = views[w].surface_velocity;
        const Index ny = views[w].grid.ny, stride = 2 * ny + 1;
        for (Index p = 0; p < s.bound.size(); ++p) {
            const Index a = 2 * (p / ny) * stride + 2 * (p % ny);
            rings.push_back({corners(s.grid, a, stride), corners(v, a, stride), s.bound[p]});
        }
        for (int j = 0; j < ny; ++j) {
            for (std::size_t k = 0; k < s.strips.size(); ++k)
                rings.push_back({s.ring(k, j), {u, u, u, u}, s.strips[k].circulation[j]});
            const Index a = s.grid.rows() - stride + 2 * j;
            const Vec x = s.grid.row(a), y = s.grid.row(a + 2);
            rings.push_back(
                {{x, x, y, y}, {v.row(a), u, u, v.row(a + 2)}, s.bound[s.bound.size() - ny + j]});
        }
    }
    return rings;
}
} // namespace

std::vector<Points> initial_flow(std::span<const MovingWing> views, const PrescribedWake& wake,
                                 const Vec& convection) {
    if (views.size() != wake.wings().size() || !convection.allFinite())
        throw std::invalid_argument("invalid wake derivative");
    for (std::size_t w = 0; w < views.size(); ++w) {
        const auto& s = wake.wings()[w];
        const auto& view = views[w];
        if (view.id != s.id || view.grid.ny != s.trailing.rows() - 1 ||
            view.surface_velocity.rows() != s.grid.rows() || !view.surface_velocity.allFinite())
            throw std::invalid_argument("inconsistent initial motion");
    }
    const auto rings = sources(views, wake, convection);
    std::vector<Points> result;
    for (std::size_t w = 0; w < views.size(); ++w) {
        const auto& s = wake.wings()[w];
        const auto& v = views[w].surface_velocity;
        const Index ny = views[w].grid.ny, stride = 2 * ny + 1;
        Points known = Points::Zero(v.rows(), 3);
        for (Index p = 0; p < s.bound.size(); ++p) {
            const Index a = 2 * (p / ny) * stride + 2 * (p % ny), k = a + stride + 1;
            const Ring x = corners(s.grid, a, stride), dx = corners(v, a, stride);
            const Vec ac = x[2] - x[0], bd = x[3] - x[1], area = ac.cross(bd);
            const Vec delta = (dx[2] - dx[0]).cross(bd) + ac.cross(dx[3] - dx[1]);
            const Vec n = area.normalized(), dn = (delta - n * n.dot(delta)) / area.norm();
            const Vec target = s.grid.row(k), velocity = v.row(k);
            Field field{s.relative_flow.row(k)};
            for (const auto& ring : rings) {
                if (ring.gamma == 0)
                    continue;
                for (int j = 0; j < 4; ++j) {
                    const int l = (j + 1) % 4;
                    add(field, target - ring.x[j], target - ring.x[l], velocity - ring.velocity[j],
                        velocity - ring.velocity[l], ring.gamma);
                }
            }
            known.row(k) = field.rate + n * dn.dot(field.velocity);
        }
        if (!known.allFinite())
            throw std::domain_error("nonfinite initial flow rate");
        result.push_back(std::move(known));
    }
    return result;
}
} // namespace uvlas
