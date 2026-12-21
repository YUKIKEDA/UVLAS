#include "aero.hpp"

#include "wake.hpp"

#include <Eigen/Geometry>
#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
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

} // namespace

Vec segment_velocity(const Vec& first, const Vec& last, const Vec& target) {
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

namespace {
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
    for (Index i = 0; i < nx; ++i) {
        for (Index j = 0; j < ny; ++j) {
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
        value += segment_velocity(ring[k], ring[(k + 1) % 4], target);
    if (!value.allFinite())
        throw std::domain_error("invalid vortex velocity");
    return value;
}

namespace {
struct Circulation {
    Eigen::VectorXd gamma, residual;
};

// Only a steady attached wake contributes columns. Detached strips enter the
// known velocity, leaving the solve dimension equal to the bound panel count.
template <class Flow>
Circulation solve_bound(const std::vector<Panel>& panels, Flow flow,
                        std::optional<double> wake_length) {
    const auto count = panels.size();
    if (!count)
        throw std::invalid_argument("empty panel set");
    constexpr auto max_index = static_cast<std::size_t>(std::numeric_limits<Index>::max());
    if (count > max_index / sizeof(double) / count)
        throw std::length_error("aerodynamic matrix too large");
    const auto size = static_cast<Index>(count);
    Eigen::MatrixXd a(size, size);
    Eigen::VectorXd rhs(size);
    for (std::size_t j = 0; j < count; ++j) {
        const auto& source = panels[j];
        const Index col = static_cast<Index>(j);
        rhs[col] = -source.normal.dot(flow(source, col));
        Ring sheet;
        if (wake_length && source.trailing) {
            sheet = wake(source, *wake_length);
            (void)normal(sheet);
        }
        for (std::size_t i = 0; i < count; ++i) {
            const auto& target = panels[i];
            if (i < j)
                check_pair(source, target);
            Vec velocity = ring_velocity(source.ring, target.center);
            if (wake_length && source.trailing)
                velocity += ring_velocity(sheet, target.center);
            a(static_cast<Index>(i), col) = velocity.dot(target.normal);
        }
    }
    if (!a.allFinite() || !rhs.allFinite())
        throw std::domain_error("invalid influence coefficients");
    const Eigen::PartialPivLU<Eigen::MatrixXd> lu(a);
    if (!(lu.rcond() > std::numeric_limits<double>::epsilon()))
        throw std::domain_error("singular aerodynamic system");
    Eigen::VectorXd gamma = lu.solve(rhs);
    Eigen::VectorXd residual = a * gamma - rhs;
    if (!gamma.allFinite() || !residual.allFinite())
        throw std::domain_error("invalid circulation");
    return {std::move(gamma), std::move(residual)};
}
} // namespace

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
    const auto [gamma, residual] =
        solve_bound(panels, [&](const Panel&, Index) { return wind; }, wake_length);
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
                        velocity +=
                            gamma[column] * segment_velocity(source.ring[side],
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

Ring WingHistory::ring(std::size_t strip, int j) const {
    const auto& back = strips.at(strip).downstream;
    const auto& front = strip ? strips[strip - 1].downstream : trailing;
    if (j < 0 || j >= back.rows() - 1 || front.rows() != back.rows())
        throw std::out_of_range("invalid wake strip index");
    return {front.row(j), back.row(j), back.row(j + 1), front.row(j + 1)};
}

PrescribedWake::PrescribedWake(double time, std::span<const MovingWing> wings)
    : PrescribedWake(time, wings, nullptr, Vec::Zero()) {}

PrescribedWake PrescribedWake::trial(double time, std::span<const MovingWing> wings,
                                     const Vec& convection) const {
    if (!(time > time_) || wings.size() != wings_.size())
        throw std::invalid_argument("invalid wake transition");
    return PrescribedWake(time, wings, this, (time - time_) * convection);
}

PrescribedWake::PrescribedWake(double time, std::span<const MovingWing> wings,
                               const PrescribedWake* parent, const Vec& shift,
                               std::span<const std::vector<Points>> positions)
    : time_(time) {
    if (wings.empty() || !std::isfinite(time) || !shift.allFinite())
        throw std::invalid_argument("invalid prescribed wake");
    std::vector<Panel> panels;
    wings_.reserve(wings.size());
    for (const auto& wing : wings) {
        if (std::ranges::any_of(wings_, [&](const auto& w) { return w.id == wing.id; }))
            throw std::invalid_argument("duplicate wing");
        const auto& grid = wing.grid;
        auto set = discretize(grid);
        const Index n = static_cast<Index>(set.size());
        if (wing.gust.rows() != grid.points.rows() ||
            wing.surface_velocity.rows() != grid.points.rows())
            throw std::invalid_argument("invalid velocity grid");
        Points relative = (wing.gust.rowwise() + wing.wind.transpose()) - wing.surface_velocity;
        if (!relative.allFinite())
            throw std::invalid_argument("invalid panel velocities");
        WingHistory next{wing.id,
                         grid.points,
                         std::move(relative),
                         Points(grid.ny + 1, 3),
                         Eigen::VectorXd(n),
                         {},
                         0};
        const auto last = grid.points.rows() - (2 * grid.ny + 1);
        for (Index j = 0; j <= grid.ny; ++j)
            next.trailing.row(j) = grid.points.row(last + 2 * j);
        if (parent && !wing.initial_strips.empty())
            throw std::invalid_argument("cannot replace wake in an advancing trial");
        if (parent) {
            const auto& old = parent->wings_[wings_.size()];
            if (old.id != wing.id || old.trailing.rows() != next.trailing.rows() ||
                old.bound.size() != n)
                throw std::invalid_argument("changed wake discretization");
            next.strips.reserve(old.strips.size() + 1);
            next.strips.push_back({time, old.trailing, old.bound.tail(grid.ny)});
            for (const auto& strip : old.strips)
                next.strips.push_back(strip);
            for (std::size_t k = 0; k < next.strips.size(); ++k) {
                auto& strip = next.strips[k];
                if (positions.empty())
                    strip.downstream.rowwise() += shift.transpose();
                else
                    strip.downstream = positions[wings_.size()][k];
                if (!strip.downstream.allFinite())
                    throw std::domain_error("nonfinite wake position");
            }
            // A rigid shift preserves old panels. A free wake can fold any strip.
            const auto check = positions.empty() ? std::size_t{1} : next.strips.size();
            for (std::size_t k = 0; k < check; ++k)
                for (int j = 0; j < grid.ny; ++j)
                    (void)normal(next.ring(k, j));
        } else {
            for (const auto& strip : wing.initial_strips) {
                if (!std::isfinite(strip.release_time) || strip.release_time > time ||
                    (!next.strips.empty() &&
                     strip.release_time >= next.strips.back().release_time) ||
                    strip.circulation.size() != grid.ny || strip.downstream.rows() != grid.ny + 1 ||
                    !strip.circulation.allFinite() || !strip.downstream.allFinite())
                    throw std::invalid_argument("invalid initial wake strip");
                next.strips.push_back(strip);
                for (int j = 0; j < grid.ny; ++j)
                    (void)normal(next.ring(next.strips.size() - 1, j));
            }
        }
        panels.insert(panels.end(), set.begin(), set.end());
        wings_.push_back(std::move(next));
    }
    Points known(static_cast<Index>(panels.size()), 3);
    Index offset = 0;
    for (const auto& wing : wings_) {
        const Index stride = 2 * wing.trailing.rows() - 1;
        for (Index i = 1; i * stride < wing.grid.rows(); i += 2)
            for (Index j = 1; j < stride; j += 2)
                known.row(offset++) = wing.relative_flow.row(i * stride + j);
    }
    const auto [gamma, residual] = solve_bound(
        panels,
        [&](const Panel& panel, Index i) {
            Vec velocity = known.row(i);
            for (const auto& w : wings_)
                for (std::size_t k = 0; k < w.strips.size(); ++k)
                    for (int j = 0; j < w.strips[k].circulation.size(); ++j)
                        velocity +=
                            w.strips[k].circulation[j] * ring_velocity(w.ring(k, j), panel.center);
            return velocity;
        },
        std::nullopt);
    offset = 0;
    for (auto& w : wings_) {
        w.bound = gamma.segment(offset, w.bound.size());
        w.residual = residual.segment(offset, w.bound.size()).cwiseAbs().maxCoeff();
        offset += w.bound.size();
    }
}
} // namespace uvlas
