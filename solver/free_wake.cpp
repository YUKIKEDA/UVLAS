#include "wake.hpp"

#include <Eigen/Geometry>

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace uvlas {
namespace {
using Vec = Eigen::Vector3d;
using Index = Eigen::Index;
using Rows = std::vector<std::vector<Points>>;

// A material index, not a distance tolerance, identifies an incident segment.
// Row zero is the trailing edge, increasing downstream; surface rows are negative.
struct Node {
    std::size_t wing;
    Index row, span;
    bool operator==(const Node&) const = default;
};
struct Line {
    Node a, b;
    Vec first, last;
    double strength;
};

std::vector<Line> lines(std::span<const WingHistory> wings) {
    std::vector<Line> result;
    for (std::size_t w = 0; w < wings.size(); ++w) {
        const auto& wing = wings[w];
        const Index ny = wing.trailing.rows() - 1, nx = wing.bound.size() / ny, stride = 2 * ny + 1;
        const auto add = [&](Index i, Index j, const std::array<Vec, 4>& x, double gamma) {
            const std::array<Node, 4> ids{
                {{w, i, j}, {w, i + 1, j}, {w, i + 1, j + 1}, {w, i, j + 1}}};
            for (std::size_t k = 0; k < 4; ++k) {
                const auto next = (k + 1) % 4;
                result.push_back({ids[k], ids[next], x[k], x[next], gamma});
            }
        };
        for (Index i = 0; i < nx; ++i)
            for (Index j = 0; j < ny; ++j) {
                const auto a = 2 * i * stride + 2 * j, b = a + 2 * stride;
                add(i - nx, j,
                    {wing.grid.row(a), wing.grid.row(b), wing.grid.row(b + 2),
                     wing.grid.row(a + 2)},
                    wing.bound[i * ny + j]);
            }
        for (std::size_t k = 0; k < wing.strips.size(); ++k)
            for (int j = 0; j < ny; ++j)
                add(static_cast<Index>(k), j, wing.ring(k, j), wing.strips[k].circulation[j]);
    }
    return result;
}

// Integral of dl x (x-r) / (4 pi (|x-r|^2 + core^2)^(3/2)).
// Use the Gram determinant for the near-collinear, opposite-vector case.
Vec induced(const Line& line, const Vec& x, double core2) {
    const Vec r = x - line.first, s = x - line.last, edge = line.last - line.first;
    const Vec cross = edge.cross(r);
    const double a = std::sqrt(r.squaredNorm() + core2), b = std::sqrt(s.squaredNorm() + core2);
    const double dot = r.dot(s) + core2;
    const double sum =
        dot < 0 ? (cross.squaredNorm() + core2 * edge.squaredNorm()) / (a * b - dot) : a * b + dot;
    const double denominator = 4 * std::numbers::pi * a * b * sum;
    if (!(denominator > 0 && std::isfinite(denominator)))
        throw std::domain_error("invalid regularized wake segment");
    return cross * (line.strength * (a + b) / denominator);
}

Rows velocities(const PrescribedWake& state, const FreeWake& model, bool predictor) {
    const auto wings = state.wings();
    const auto sources = lines(wings);
    Rows result(wings.size());
    for (std::size_t w = 0; w < wings.size(); ++w) {
        const auto& wing = wings[w];
        // In the predictor the old trailing edge has become downstream row 1.
        for (std::size_t k = predictor ? 1u : 0u; k <= wing.strips.size(); ++k) {
            const Points& row = k ? wing.strips[k - 1].downstream : wing.trailing;
            auto& v = result[w].emplace_back(row.rows(), 3);
            for (Index j = 0; j < row.rows(); ++j) {
                const Node node{w, static_cast<Index>(k), j};
                const Vec x = row.row(j);
                Vec velocity = model.background(state.time(), x);
                for (const auto& source : sources)
                    if (source.a != node && source.b != node)
                        velocity += induced(source, x, model.core_radius * model.core_radius);
                if (!velocity.allFinite())
                    throw std::domain_error("nonfinite wake transport velocity");
                v.row(j) = velocity.transpose();
            }
        }
    }
    return result;
}

void validate_retention(double retention) {
    if (!(retention > 0 && std::isfinite(retention)))
        throw std::invalid_argument("invalid wake retention");
}
} // namespace

PrescribedWake PrescribedWake::trial_free(double time, std::span<const MovingWing> wings,
                                          const FreeWake& model) const {
    const double dt = time - time_, core2 = model.core_radius * model.core_radius;
    validate_retention(model.retention);
    if (!(dt > 0 && std::isfinite(dt) && model.core_radius > 0 && core2 > 0 &&
          std::isfinite(core2)) ||
        !model.background || wings.size() != wings_.size())
        throw std::invalid_argument("invalid free wake transition");
    const auto first = velocities(*this, model, false);
    Rows positions(wings_.size());
    const auto advance = [&](const Rows* second) {
        for (std::size_t w = 0; w < wings_.size(); ++w) {
            const auto& source = wings_[w];
            positions[w].resize(first[w].size());
            for (std::size_t k = 0; k < first[w].size(); ++k) {
                const Points& x = k ? source.strips[k - 1].downstream : source.trailing;
                if (second)
                    positions[w][k] = x + (.5 * dt) * (first[w][k] + (*second)[w][k]);
                else
                    positions[w][k] = x + dt * first[w][k];
            }
        }
    };
    advance(nullptr);
    const PrescribedWake predictor(time, wings, this, Vec::Zero(), positions);
    const auto second = velocities(predictor, model, true);
    advance(&second);
    return PrescribedWake(time, wings, this, Vec::Zero(), positions);
}

PrescribedWake PrescribedWake::commit(double retention) && {
    validate_retention(retention);
    for (auto& wing : wings_)
        while (!wing.strips.empty() && time_ - wing.strips.back().release_time > retention)
            wing.strips.pop_back();
    return std::move(*this);
}
} // namespace uvlas
