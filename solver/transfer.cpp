#include "transfer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <vector>

namespace uvlas {
namespace {
// Eigen's default sparse storage index also bounds the number of entries.
int node_count(int nx, int ny, int entries_per_node) {
    if (nx <= 0 || ny <= 0)
        throw std::invalid_argument("grid dimensions must be positive");
    const auto width = 2LL * nx + 1;
    const auto height = 2LL * ny + 1;
    if (width > std::numeric_limits<int>::max() / entries_per_node / height)
        throw std::length_error("grid exceeds sparse index capacity");
    return static_cast<int>(width * height);
}

struct Axis {
    int first;
    std::array<double, 3> weight;
};

Axis locate(int point, int panels, int elements, bool cosine) {
    int cell = 0;
    double t = 0;
    if (cosine && point != panels) {
        // Half-angle form avoids cancellation next to the first edge.
        // Reflect about the central sample, whose coordinate is exactly 1/2.
        const int distance = std::min(point, 2 * panels - point);
        const double sine = std::sin(std::numbers::pi * distance / (4.0 * panels));
        const double fraction = point < panels ? sine * sine : 1.0 - sine * sine;
        const double scaled = fraction * elements;
        cell = std::min(static_cast<int>(scaled), elements - 1);
        t = 2.0 * (scaled - cell) - 1.0;
    } else {
        // Integer division assigns interfaces exactly, including the final edge.
        const std::int64_t scaled = static_cast<std::int64_t>(point) * elements;
        cell = std::min(static_cast<int>(scaled / (2 * panels)), elements - 1);
        const auto offset = scaled - static_cast<std::int64_t>(2 * panels) * cell;
        t = static_cast<double>(offset - panels) / panels;
    }
    return {2 * cell, {0.5 * t * (t - 1), 1 - t * t, 0.5 * t * (t + 1)}};
}
} // namespace

Eigen::SparseMatrix<double> transfer(const Plate& plate, int nx, int ny, double zeta, bool cosine) {
    if (!std::isfinite(zeta) || std::abs(zeta) > 1)
        throw std::invalid_argument("material coordinate outside [-1, 1]");
    for (double length : {plate.chord, plate.span, plate.thickness})
        if (!std::isfinite(length) || length <= 0)
            throw std::invalid_argument("plate dimensions must be finite and positive");

    const int depth = zeta == 0 ? 1 : 3;
    const int rows = node_count(nx, ny, 9 * depth);
    const int columns = 3 * node_count(plate.nx, plate.ny, 3);
    const std::array factors{1.0, zeta, zeta * zeta};
    std::vector<Eigen::Triplet<double>> entries;
    entries.reserve(static_cast<std::size_t>(rows * 9 * depth));
    for (int i = 0; i <= 2 * nx; ++i) {
        const auto x = locate(i, nx, plate.nx, cosine);
        for (int j = 0; j <= 2 * ny; ++j) {
            const auto y = locate(j, ny, plate.ny, cosine);
            const int row = i * (2 * ny + 1) + j;
            for (int a = 0; a < 3; ++a) {
                for (int b = 0; b < 3; ++b) {
                    const double weight = x.weight[static_cast<std::size_t>(a)] *
                                          y.weight[static_cast<std::size_t>(b)];
                    if (weight == 0)
                        continue;
                    const int node = (x.first + a) * (2 * plate.ny + 1) + y.first + b;
                    for (int k = 0; k < depth; ++k)
                        entries.emplace_back(row, 3 * node + k,
                                             weight * factors[static_cast<std::size_t>(k)]);
                }
            }
        }
    }
    Eigen::SparseMatrix<double> result(rows, columns);
    result.setFromTriplets(entries.begin(), entries.end());
    return result;
}
} // namespace uvlas
