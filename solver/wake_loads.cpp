#include "wake.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <utility>

namespace uvlas {
namespace {
using Vec = Eigen::Vector3d;
using Index = Eigen::Index;
using Edge = std::pair<Index, Index>;

struct Filament {
    Vec first, last;
    double strength;
};

struct SurfaceEdge {
    std::size_t wing;
    Edge nodes;
    Filament vortex;
};

void assemble(const WingHistory& w, std::size_t wing, double density, const Eigen::VectorXd& rates,
              Points& forces, std::vector<SurfaceEdge>& edges, std::vector<Filament>& detached) {
    const Index ny = w.trailing.rows() - 1, stride = 2 * ny + 1;
    std::map<Edge, double> strengths;
    for (Index p = 0; p < w.bound.size(); ++p) {
        const Index j = p % ny, a = 2 * (p / ny) * stride + 2 * j;
        const std::array<Index, 4> ids{a, a + 2 * stride, a + 2 * stride + 2, a + 2};
        for (std::size_t k = 0; k < 4; ++k) {
            const auto x = ids[k], y = ids[(k + 1) % 4];
            strengths[std::minmax(x, y)] += (x < y ? w.bound[p] : -w.bound[p]);
        }
        const Vec ac = w.grid.row(ids[2]) - w.grid.row(ids[0]);
        const Vec bd = w.grid.row(ids[3]) - w.grid.row(ids[1]);
        // The actual collocation point can differ from the average of the corners.
        forces.row(a + stride + 1) = -.5 * density * rates[p] * ac.cross(bd).transpose();
    }
    for (std::size_t k = 0; k < w.strips.size(); ++k) {
        for (int j = 0; j < ny; ++j) {
            const auto ring = w.ring(k, j);
            const double g = w.strips[k].circulation[j];
            // Merge the upstream edge of the newest strip with the bound TE.
            // All other wake segments induce velocity but carry no body load.
            if (k == 0) {
                const Index a = w.grid.rows() - stride + 2 * j;
                strengths.at({a, a + 2}) -= g;
            }
            for (std::size_t l = 0; l < (k == 0 ? 3u : 4u); ++l)
                detached.push_back({ring[l], ring[(l + 1) % 4], g});
        }
    }
    for (const auto& [nodes, g] : strengths)
        edges.push_back({wing, nodes, {w.grid.row(nodes.first), w.grid.row(nodes.second), g}});
}

Vec induced(const Filament& line, const Vec& x) {
    return line.strength * segment_velocity(line.first, line.last, x);
}
} // namespace

std::vector<Points> PrescribedWake::loads(double density,
                                          std::span<const Eigen::VectorXd> rates) const {
    if (!(density > 0.) || !std::isfinite(density) || rates.size() != wings_.size())
        throw std::invalid_argument("invalid unsteady load input");
    std::vector<SurfaceEdge> edges;
    std::vector<Filament> detached;
    std::vector<Points> result;
    for (std::size_t i = 0; i < wings_.size(); ++i) {
        const auto& w = wings_[i];
        if (rates[i].size() != w.bound.size() || !rates[i].allFinite())
            throw std::invalid_argument("invalid circulation rates");
        result.push_back(Points::Zero(w.grid.rows(), 3));
        assemble(w, i, density, rates[i], result.back(), edges, detached);
    }
    for (const auto& edge : edges) {
        const auto& line = edge.vortex;
        const auto [a, b] = edge.nodes;
        const auto& flow = wings_[edge.wing].relative_flow;
        auto& forces = result[edge.wing];
        // Two Gauss points on the straight vortex. Use the same interpolation
        // for local velocity and its transpose for endpoint forces.
        for (double sign : {-1., 1.}) {
            const double t = .5 + sign / std::sqrt(12.);
            const Vec x = (1 - t) * line.first + t * line.last;
            Vec v = (1 - t) * flow.row(a) + t * flow.row(b);
            for (const auto& source : edges)
                if (&source != &edge)
                    v += induced(source.vortex, x);
            for (const auto& source : detached)
                v += induced(source, x);
            const Vec f = .5 * density * line.strength * v.cross(line.last - line.first);
            forces.row(a) += (1 - t) * f.transpose();
            forces.row(b) += t * f.transpose();
        }
    }
    for (const auto& f : result)
        if (!f.allFinite())
            throw std::domain_error("invalid unsteady force");
    return result;
}
} // namespace uvlas
