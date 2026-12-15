#include "pg_conditioning_test_support.hpp"
#include "pg_joint_fold.hpp"

#include <algorithm>
#include <map>

namespace {
using namespace pg_conditioning_test;
using Row = std::array<core::Index, 5>;
using Column = std::map<Row, Q>;
using Span = std::map<Row, Column>;
template <class Key>
bool extend(std::map<Key, std::map<Key, Q>>& span, std::map<Key, Q> u) {
    while (!u.empty()) {
        const auto [key, pivot] = *u.begin();
        if (pivot == 0) {
            u.erase(u.begin());
            continue;
        }
        const auto it = span.find(key);
        if (it == span.end()) {
            std::erase_if(u, [](const auto& pair) { return pair.second == 0; });
            for (auto& [k, x] : u)
                x /= pivot;
            span.emplace(key, std::move(u));
            return true;
        }
        for (const auto& [k, v] : it->second)
            u[k] -= pivot * v;
    }
    return false;
}
Span plane(int n, int twentieths) {
    Fixture f(n);
    const auto zero = f.r("0"), width = f.r(std::to_string(twentieths), "4");
    const ExactChartPolynomial flat;
    f.graph = take(PgGraph::prepare({zero, width, zero, flat, n, PgGraphConvention::Version1},
                                    {exact_limits(), 64, {}}, f.input_plan));
    core::Workspace ws{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    auto dictionary = take(PgCoefficientDictionary::prepare(
        f.chart_graph(), {exact_limits(), 2000, 20000000, 100000, {}}, ws, plan));
    auto partition = take(PgIntegrationPartition::prepare(f.request(), limits(), ws, plan));
    const auto rank = take(
        PgRankPreparation::prepare(dictionary, partition, {profile, steps, 128, {}}, ws, plan));
    const auto rows = take(rank.rows());
    const auto count = take(rank.preparation()).rank;
    const auto algebra = query_limits().algebra;
    std::vector<Column> basis(count);
    for (std::size_t k = 0; k < count; ++k) {
        const PgRankBasisColumn j{static_cast<core::Index>(k)};
        for (auto i : take(rank.basis_indices(j))) {
            const auto& r = rows[i];
            const Row key{r.powers.second, r.cell.second, static_cast<core::Index>(r.field),
                          r.cell.first, r.powers.first};
            basis[k][key] = q(take(rank.basis(j, i, algebra, plan)));
        }
    }
    std::ranges::sort(basis, {}, &Column::size);
    // Each row is a local monomial on [-1,1]^2. Integrate the second variable
    // and replicate the constant result across all width cells.
    Span full, average;
    for (auto& c : basis) {
        Column v;
        for (const auto& [key, x] : c) {
            const auto [b, y, d, s, a] = key;
            if (b % 2 == 0)
                v[Row{0, 0, d, s, a}] += x / (core::Index{2} * n * (b + 1));
        }
        extend(average, std::move(v));
        const bool independent = extend(full, std::move(c));
        REQUIRE(independent);
    }
    CAPTURE(n, twentieths, count, average.size());
    REQUIRE(average.size() == static_cast<std::size_t>(33 * n + 4));
    for (const auto& [pivot, c] : average) {
        Column v;
        for (const auto& [key, x] : c)
            for (int y = 0; y < 2 * n; ++y) {
                auto row = key;
                row[1] = y;
                v[row] = x;
            }
        const bool outside = extend(full, std::move(v));
        REQUIRE_FALSE(outside);
    }
    return average;
}
using namespace pg_fold;
using Linear = std::map<int, Q>;
using Rows = std::vector<Linear>;
void add(Linear& y, const Linear& x, const Q& scale) {
    if (scale != 0)
        for (const auto& [j, v] : x)
            y[j] += v * scale;
}
// Monomial x^i in the Legendre basis on [-1,1].
Rows powers_table() {
    Rows table(powers);
    table[0][0] = 1;
    for (int i = 1; i < powers; ++i) {
        for (const auto& [k, v] : table[static_cast<std::size_t>(i - 1)]) {
            auto& row = table[static_cast<std::size_t>(i)];
            row[k + 1] += v * (k + 1) / (2 * k + 1);
            if (k)
                row[k - 1] += v * k / (2 * k + 1);
        }
    }
    return table;
}
struct Assembly {
    int n, layers;
    Rows coefficients;
    std::map<int, Linear> constraints;
    int count{};
    Assembly(int mesh, int layers_, int height, const std::array<Span, 3>& spaces)
        : n(mesh),
          layers(layers_),
          coefficients(static_cast<std::size_t>(3 * layers * 2 * n * cell_size)) {
        const auto table = powers_table();
        const Q half = Q{height} / (8 * layers);
        const std::array<Q, 3> scale{1, half, half * half / 2};
        int panel = 0;
        for (const auto& space : spaces)
            for (int p = 0; p < layers; ++p, ++panel) {
                for (const auto& [pivot, column] : space) {
                    for (const auto& [row, x] : column) {
                        const auto [b, y, d, s, a] = row;
                        for (const auto& [k, v] : table.at(static_cast<std::size_t>(a)))
                            for (const auto& [j, w] : table.at(static_cast<std::size_t>(d)))
                                value(panel, static_cast<int>(s), j, k)[count] +=
                                    x * v * w * scale.at(static_cast<std::size_t>(d));
                    }
                    ++count;
                }
            }
    }
    Linear& value(int panel, int cell, int d, int a) {
        const auto slot = (panel * 2 * n + cell) * cell_size + d * powers + a;
        return coefficients.at(static_cast<std::size_t>(slot));
    }
    Linear end(int panel, int side, int d) {
        Linear out;
        for (int a = 0; a < powers; ++a)
            add(out, value(panel, side > 0 ? 2 * n - 1 : 0, d, a), a % 2 ? side : 1);
        return out;
    }
    Linear surface(int panel, int side, int cell, int a) {
        Linear out;
        for (int d = 0; d < 3; ++d)
            add(out, value(panel, cell, d, a), d == 1 ? side : 1);
        return out;
    }
    void attach(int layer) {
        const int pad = 2 * layers - 1, rib = 2 * layers + layer;
        std::array<Linear, 3> edge{end(rib, -1, 0), end(rib, -1, 1), end(rib, -1, 2)};
        // Extend the polynomial identity over each cell overlapping the footprint.
        for (int s = 0; s < 2 * n; ++s) {
            if ((s + 1) * layers <= layer * 2 * n || s * layers >= (layer + 1) * 2 * n)
                continue;
            const Q slope = -Q{layers} / (2 * n);
            const Q center = 1 + 2 * layer + (2 * s + 1) * slope;
            for (int a = 0; a < powers; ++a) {
                auto row = surface(pad, 1, s, a);
                if (a == 0) {
                    add(row, edge[0], -1);
                    add(row, edge[1], -center);
                    add(row, edge[2], (1 - 3 * center * center - slope * slope) / 2);
                } else if (a == 1) {
                    add(row, edge[1], -slope);
                    add(row, edge[2], -3 * center * slope);
                } else if (a == 2)
                    add(row, edge[2], -slope * slope);
                extend(constraints, std::move(row));
            }
        }
    }
    void join() {
        for (int j = 0; j < layers; ++j) {
            for (int d = 0; d < 3; ++d) {
                extend(constraints, end(j, -1, d));
                auto row = end(j, 1, d);
                add(row, end(layers + j, -1, d), -1);
                extend(constraints, std::move(row));
            }
            if (j + 1 < layers)
                for (int part = 0; part < 3; ++part) {
                    const int side = part == 2 ? -1 : 1, panel = part * layers + j;
                    for (int s = 0; s < 2 * n; ++s)
                        for (int a = 0; a < powers; ++a) {
                            auto row = surface(panel, side, s, a);
                            add(row, surface(panel + 1, -side, s, a), -1);
                            extend(constraints, std::move(row));
                        }
                }
            attach(j);
        }
    }
    [[nodiscard]] Matrix kernel() const {
        Rows result(static_cast<std::size_t>(count));
        int free = 0;
        for (int i = count - 1; i >= 0; --i) {
            auto& x = result.at(static_cast<std::size_t>(i));
            const auto it = constraints.find(i);
            if (it == constraints.end())
                x[free++] = 1;
            else
                for (const auto& [j, v] : it->second)
                    if (i != j)
                        add(x, result.at(static_cast<std::size_t>(j)), -v);
        }
        Matrix basis = Matrix::Zero(static_cast<Eigen::Index>(coefficients.size()), free);
        for (std::size_t i = 0; i < coefficients.size(); ++i) {
            Linear row;
            for (const auto& [j, v] : coefficients[i])
                add(row, result.at(static_cast<std::size_t>(j)), v);
            for (const auto& [k, v] : row)
                basis(static_cast<Eigen::Index>(i), k) = v.convert_to<double>();
        }
        return basis;
    }
};
TEST_CASE("Non-affine folded shell converges to independent P2 elasticity",
          "[V-PG][V-JOINT][CN-D01][CN-D07][CN-D08]") {
    for (const int h : {2, 1}) {
        const auto coarse = reference(h, 2), medium = reference(h, 4), fine = reference(h, 8);
        REQUIRE(coarse > 0);
        CHECK(std::abs(fine / medium - 1) < .002);
        REQUIRE(coarse < medium);
        REQUIRE(medium < fine);
        std::map<std::pair<int, int>, double> errors;
        for (const int n : {1, 2, 4}) {
            const std::array<Span, 3> spaces{plane(n, 20 - h), plane(n, h), plane(n, 10)};
            for (const int layers : {1, 2, 4}) {
                CAPTURE(h, n, layers);
                Assembly system(n, layers, h, spaces);
                system.join();
                const Field field{n, layers, h, system.kernel()};
                REQUIRE(field.free.cols() > 0);
                const auto [tip, residual, gap] = solve(field);
                const double error = std::abs(tip / fine - 1);
                CAPTURE(tip, residual, gap, error);
                CHECK(residual < 1e-8);
                CHECK(gap < 1e-9);
                REQUIRE(tip > 0);
                if (n > 1)
                    CHECK(error < errors.at(std::pair{n / 2, layers}));
                if (layers > 1)
                    CHECK(error < errors.at(std::pair{n, layers / 2}));
                errors.emplace(std::pair{n, layers}, error);
            }
        }
        CHECK(errors.at(std::pair{4, 4}) < .01);
    }
}
} // namespace

pg_fold::Result pg_fold::layer_response(int twentieths, int layers, int mesh) {
    const std::array<Span, 3> spaces{plane(mesh, 20 - twentieths), plane(mesh, twentieths),
                                     plane(mesh, 10)};
    Assembly system(mesh, layers, twentieths, spaces);
    system.join();
    return solve({mesh, layers, twentieths, system.kernel()});
}
