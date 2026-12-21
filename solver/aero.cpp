#include "aero.hpp"

#include <Eigen/Geometry>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace uvlas {
namespace {
using Vec = Eigen::Vector3d;
using Ring = std::array<Vec, 4>;
using Index = Eigen::Index;
using Edge = std::pair<Index, Index>;

struct Panel {
    Ring ring;
    Vec center, normal;
    std::array<Index, 4> corners;
    bool trailing;
    const Points* surface;
    Vec low, high;
};

Vec segment(const Vec& first, const Vec& last, const Vec& target) {
    if (first == last)
        throw std::domain_error("zero-length vortex segment");
    const Vec r = target - first, s = target - last;
    const Vec cross = (last - first).cross(r);
    const double a = r.norm(), b = s.norm(), dot = r.dot(s);
    // Avoid cancellation in |r||s| + r.s when the point is near the segment.
    const double sum = dot < 0 ? cross.squaredNorm() / (a * b - dot) : a * b + dot;
    const double denom = 4 * std::numbers::pi * a * b * sum;
    if (!(denom > 0) || !std::isfinite(denom))
        throw std::domain_error("singular vortex segment");
    return cross * ((a + b) / denom);
}

Vec normal(const Ring& x) {
    Vec n = (x[2] - x[0]).cross(x[3] - x[1]);
    const double area = n.norm();
    if (!(area > 0) || !std::isfinite(area))
        throw std::domain_error("degenerate vortex panel");
    n /= area;
    for (std::size_t k = 0; k < 4; ++k) {
        const Vec next = x[(k + 1) % 4] - x[k], prev = x[(k + 3) % 4] - x[k];
        if (!(next.cross(prev).dot(n) > 0))
            throw std::domain_error("folded vortex panel");
    }
    return n;
}

Ring wake(const Panel& panel, double length) {
    const auto& a = panel.ring[1];
    const auto& b = panel.ring[2];
    const Vec dx{length, 0, 0};
    return {a, a + dx, b + dx, b};
}

using Triangle = std::array<Vec, 3>;

// Separating axes for two triangles, including in-plane separation when
// both lie in one plane. An exact touch between separate wings is invalid.
bool overlaps(const Triangle& a, const Triangle& b) {
    const auto separated = [&](const Vec& axis) {
        const auto range = [&](const Triangle& tri) {
            double low = axis.dot(tri[0] - a[0]), high = low;
            for (std::size_t k = 1; k < 3; ++k) {
                const auto projection = axis.dot(tri[k] - a[0]);
                low = std::min(low, projection);
                high = std::max(high, projection);
            }
            return std::pair{low, high};
        };
        const auto x = range(a), y = range(b);
        return x.second < y.first || y.second < x.first;
    };
    const auto edges = [](const Triangle& t) -> Triangle {
        return {t[1] - t[0], t[2] - t[1], t[0] - t[2]};
    };
    const auto u = edges(a), v = edges(b);
    const auto n = u[0].cross(u[1]), m = v[0].cross(v[1]);
    if (separated(n) || separated(m))
        return false;
    for (std::size_t i = 0; i < 3; ++i) {
        if (separated(n.cross(u[i])) || separated(m.cross(v[i])))
            return false;
        for (const auto& edge : v)
            if (separated(u[i].cross(edge)))
                return false;
    }
    return true;
}

void check_pair(const Panel& a, const Panel& b) {
    if ((a.high.array() < b.low.array()).any() || (b.high.array() < a.low.array()).any())
        return;
    if (a.surface == b.surface) {
        for (const auto i : a.corners)
            for (const auto j : b.corners)
                if (i == j)
                    return;
    }
    const auto triangle = [](const Ring& r, std::size_t i) -> Triangle {
        return {r[0], r[i], r[i + 1]};
    };
    for (std::size_t i = 1; i <= 2; ++i)
        for (std::size_t j = 1; j <= 2; ++j)
            if (overlaps(triangle(a.ring, i), triangle(b.ring, j)))
                throw std::domain_error("intersecting aerodynamic panels");
}

std::vector<Panel> discretize(const AeroGrid& grid) {
    const auto& [points, nx, ny] = grid;
    const Index limit = (std::numeric_limits<int>::max() - 1) / 2;
    if (nx <= 0 || ny <= 0 || nx > limit || ny > limit ||
        points.rows() / (2 * ny + 1) != 2 * nx + 1 || points.rows() % (2 * ny + 1) != 0 ||
        !points.allFinite())
        throw std::invalid_argument("invalid aerodynamic grid");
    const Index stride = 2 * ny + 1;
    std::vector<Panel> result;
    for (int i = 0; i < nx; ++i) {
        for (int j = 0; j < ny; ++j) {
            const Index k = 2 * i * stride + 2 * j;
            const std::array<Index, 4> ids{k, k + 2 * stride, k + 2 * stride + 2, k + 2};
            Ring ring;
            for (std::size_t m = 0; m < 4; ++m)
                ring[m] = points.row(ids[m]).transpose();
            const auto n = normal(ring);
            const auto count = result.size();
            if ((j > 0 && n.dot(result.back().normal) <= 0) ||
                (i > 0 && n.dot(result[count - static_cast<std::size_t>(ny)].normal) <= 0))
                throw std::domain_error("inconsistent panel orientation");
            const Vec center = points.row(k + stride + 1).transpose();
            Vec low = ring[0], high = ring[0];
            for (std::size_t side = 0; side < 4; ++side) {
                low = low.cwiseMin(ring[side]);
                high = high.cwiseMax(ring[side]);
                const Vec edge = ring[(side + 1) % 4] - ring[side];
                if (!(edge.cross(center - ring[side]).dot(n) > 0))
                    throw std::domain_error("collocation point outside aerodynamic panel");
            }
            result.push_back({ring, center, n, ids, i == nx - 1, &points, low, high});
        }
    }
    return result;
}
} // namespace

Eigen::Vector3d ring_velocity(const Ring& ring, const Vec& target) {
    Vec value = Vec::Zero();
    for (std::size_t k = 0; k < 4; ++k)
        value += segment(ring[k], ring[(k + 1) % 4], target);
    if (!value.allFinite())
        throw std::domain_error("invalid vortex velocity");
    return value;
}

std::vector<AirLoads> aerodynamic(std::span<const AeroGrid> surfaces, const Vec& wind,
                                  double density, double wake_length, EdgeVelocity mode) {
    if (mode != EdgeVelocity::Prescribed && mode != EdgeVelocity::IncludeInduction)
        throw std::invalid_argument("invalid edge velocity model");
    if (surfaces.empty() || !wind.allFinite() || !(density > 0) || !std::isfinite(density) ||
        !(wake_length > 0) || !std::isfinite(wake_length))
        throw std::invalid_argument("invalid aerodynamic inputs");
    std::vector<Panel> panels;
    for (const auto& surface : surfaces) {
        auto set = discretize(surface);
        panels.insert(panels.end(), set.begin(), set.end());
    }
    const auto count = panels.size();
    constexpr auto max_index = static_cast<std::size_t>(std::numeric_limits<Index>::max());
    if (count > max_index / sizeof(double) / count)
        throw std::length_error("aerodynamic matrix too large");
    const auto size = static_cast<Index>(count);
    Eigen::MatrixXd a(size, size);
    Eigen::VectorXd rhs(size);
    for (std::size_t j = 0; j < count; ++j) {
        const auto& source = panels[j];
        const Index col = static_cast<Index>(j);
        rhs[col] = -source.normal.dot(wind);
        const auto sheet = wake(source, wake_length);
        if (source.trailing)
            (void)normal(sheet);
        for (std::size_t i = 0; i < count; ++i) {
            const auto& target = panels[i];
            if (i < j)
                check_pair(source, target);
            Vec velocity = ring_velocity(source.ring, target.center);
            if (source.trailing)
                velocity += ring_velocity(sheet, target.center);
            a(static_cast<Index>(i), col) = velocity.dot(target.normal);
        }
    }
    if (!a.allFinite() || !rhs.allFinite())
        throw std::domain_error("invalid influence coefficients");
    const Eigen::PartialPivLU<Eigen::MatrixXd> lu(a);
    if (!(lu.rcond() > std::numeric_limits<double>::epsilon()))
        throw std::domain_error("singular aerodynamic system");
    const Eigen::VectorXd gamma = lu.solve(rhs);
    const Eigen::VectorXd residual = a * gamma - rhs;
    if (!gamma.allFinite() || !residual.allFinite())
        throw std::domain_error("invalid circulation");
    std::vector<AirLoads> results;
    Index offset = 0;
    for (const auto& surface : surfaces) {
        const auto& grid = surface.points;
        const Index n = static_cast<Index>(surface.nx) * surface.ny;
        AirLoads loads{Points::Zero(grid.rows(), 3), gamma.segment(offset, n),
                       residual.segment(offset, n).cwiseAbs().maxCoeff()};
        std::map<Edge, double> strengths;
        for (Index k = 0; k < n; ++k) {
            const auto& panel = panels[static_cast<std::size_t>(offset + k)];
            for (std::size_t side = 0; side < 4; ++side) {
                // The attached wake has equal strength and opposite TE orientation.
                if (panel.trailing && side == 1)
                    continue;
                const auto first = panel.corners[side], last = panel.corners[(side + 1) % 4];
                strengths[std::minmax(first, last)] +=
                    (first < last ? gamma[offset + k] : -gamma[offset + k]);
            }
        }
        for (const auto& [edge, strength] : strengths) {
            const auto [first, last] = edge;
            const Vec x = grid.row(first).transpose(), y = grid.row(last).transpose();
            Vec velocity = wind;
            if (mode == EdgeVelocity::IncludeInduction) {
                const Vec midpoint = (x + y) * 0.5;
                for (std::size_t j = 0; j < count; ++j) {
                    const auto& source = panels[j];
                    const auto column = static_cast<Index>(j);
                    for (std::size_t side = 0; side < 4; ++side) {
                        const auto u = source.corners[side], v = source.corners[(side + 1) % 4];
                        if (column >= offset && column < offset + n && std::min(u, v) == first &&
                            std::max(u, v) == last)
                            continue;
                        velocity += gamma[column] * segment(source.ring[side],
                                                            source.ring[(side + 1) % 4], midpoint);
                    }
                    if (source.trailing)
                        velocity +=
                            gamma[column] * ring_velocity(wake(source, wake_length), midpoint);
                }
            }
            const Vec half = 0.5 * density * strength * velocity.cross(y - x);
            loads.forces.row(first) += half.transpose();
            loads.forces.row(last) += half.transpose();
        }
        if (!loads.forces.allFinite())
            throw std::domain_error("nonfinite aerodynamic load");
        results.push_back(std::move(loads));
        offset += n;
    }
    return results;
}

AirLoads aerodynamic(const Points& grid, int nx, int ny, const Vec& wind, double density,
                     double wake_length) {
    const std::array surfaces{AeroGrid{grid, nx, ny}};
    auto result = aerodynamic(surfaces, wind, density, wake_length, EdgeVelocity::Prescribed);
    return std::move(result.front());
}
} // namespace uvlas
