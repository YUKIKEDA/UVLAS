#include "structure/pg_dictionary.hpp"

#include "structure/pg_dictionary_plan.hpp"

#include <algorithm>
#include <new>
#include <utility>

namespace uvlas::structure {
namespace {
using Q = Rational;
using Poly = Coefficients;
using numeric::Code;
using numeric::Failure;

struct Layout {
    unsigned n, side, r, d, c, base, capacity;
    std::uint64_t bytes;
};

Layout plan(unsigned n, std::size_t height_terms, PgLimits limits) {
    if ((n != 1 && n != 2 && n != 4) || height_terms > 15)
        throw Code::InvalidInput;
    const unsigned r = (n + 2) * (n + 2) + 1, d = (2 * n + 1) * (2 * n + 1) + 3,
                   c = (n + 1) * (n + 1);
    const unsigned base = r + d + c + 96 * n;
    const unsigned extra_r = n + 3 + 48 * n, extra_p = 2 * n + 4 + 48 * n;
    const unsigned capacity = base + extra_r + extra_p;
    // n<=4, at most 64 cells and 933 columns. Each trace is univariate
    // in v, multiplied by the two coefficients of 1-s in local coordinates.
    const std::uint64_t cells = 4ULL * n * n;
    const auto raw = 28 + 15 * r + 66 * d + 6 * c + 96 * n * (91 + 231);
    const auto terms = cells * (raw + 26 * extra_r + 42 * extra_p) + height_terms;
    const auto weights = 33ULL * capacity + 2ULL * base + std::uint64_t{c} * c;
    const auto bytes =
        sizeof(PgDictionaryData) + cells * (sizeof(PgCell) + sizeof(PgColumn) * (base + capacity)) +
        sizeof(PgMap) * base + sizeof(PgWeight) * weights + sizeof(Poly::value_type) * terms;
    if (limits.degree < 21 || limits.columns < capacity || limits.terms < terms ||
        limits.payload_bytes < bytes)
        throw Code::ResourceExceeded;
    return {n, 2 * n, r, d, c, base, capacity, bytes};
}

void poll(const std::stop_token& stop) {
    if (stop.stop_requested())
        throw Code::Cancelled;
}

void add(Poly& poly, Power key, const Q& value) {
    auto& sum = poly[key];
    sum += value;
    if (sum == 0)
        poly.erase(key);
}
Poly trace(const Poly& source) {
    Poly result;
    for (const auto& [key, value] : source)
        add(result, {0, key.second}, key.first % 2 == 0 ? value : -value);
    return result;
}
Poly extend(const Poly& edge, unsigned s, unsigned n) {
    Poly result;
    for (const auto& [key, value] : edge) {
        add(result, key, Q(4 * n - 2 * s - 1, 4 * n) * value);
        add(result, {1, key.second}, -value / (4 * n));
    }
    return result;
}

void anchors(PgDictionaryData& data, Layout layout, const std::stop_token& stop) {
    data.extension.resize(layout.base);
    for (const auto kind : {PgKind::AnchorR, PgKind::AnchorP}) {
        const auto field = kind == PgKind::AnchorR ? &PgColumn::r : &PgColumn::p;
        for (unsigned i = 0; i < layout.base; ++i) {
            poll(stop);
            std::array<Poly, 8> edges;
            bool active = false;
            for (unsigned t = 0; t < layout.side; ++t) {
                // Only the first row of cells touches physical s=0.
                edges[t] = trace(data.cells[t].columns[i].*field);
                active = active || !edges[t].empty();
            }
            if (!active)
                continue;
            const auto column = data.cells.front().columns.size();
            if (column >= layout.capacity)
                throw Code::InvalidInput;
            data.extension[i].push_back({static_cast<unsigned>(column), 1});
            for (auto& cell : data.cells) {
                PgColumn lift{kind, i, PgAxis::S, 0, 0, {}, {}, {}};
                lift.*field = extend(edges[cell.t], cell.s, layout.n);
                if (cell.s == 0 && trace(lift.*field) != edges[cell.t])
                    throw Code::InvalidInput;
                cell.columns.push_back(std::move(lift));
            }
        }
    }
    // For c, only i_s=0 has nonzero trace. Interpolate 1-s exactly
    // with the existing linear hats at the knots i_s/n.
    const auto start = layout.base - layout.c;
    for (unsigned j = 0; j <= layout.n; ++j) {
        auto& map = data.extension[start + j];
        for (unsigned i = 0; i < layout.n; ++i)
            map.push_back({start + i * (layout.n + 1) + j, Q(layout.n - i, layout.n)});
        for (const auto& cell : data.cells) {
            Poly sum;
            for (const auto& w : map)
                for (const auto& [k, x] : cell.columns[w.column].c)
                    add(sum, k, w.weight * x);
            const auto edge = trace(data.cells[cell.t].columns[start + j].c);
            if (sum != extend(edge, cell.s, layout.n))
                throw Code::InvalidInput;
        }
    }
}

Q greville(unsigned i, unsigned n) {
    if (i == 0)
        return 0;
    if (i == n + 1)
        return 1;
    return Q(2 * i - 1, 2 * n);
}
void put(PgMap& map, unsigned column, const Q& weight) {
    if (weight != 0)
        map.push_back({column, weight});
}

// Expand L_k(2s-1) in the local Legendre basis. Multiply by the
// affine argument using u L_j=((j+1)L_(j+1)+j L_(j-1))/(2j+1).
void curvature(PgDictionaryData& data, Layout layout, unsigned origin) {
    const Q slope(1, layout.side);
    const Q offset = Q(2 * origin + 1, layout.side) - 1;
    std::array<std::array<Q, 8>, 8> table{};
    table[0][0] = 1;
    for (unsigned k = 0; k < 7; ++k) {
        auto& next = table[k + 1];
        for (unsigned j = 0; j <= k; ++j) {
            const Q factor = table[k][j] * Q(2 * k + 1, k + 1);
            next[j] += factor * offset;
            next[j + 1] += factor * slope * Q(j + 1, 2 * j + 1);
            if (j > 0)
                next[j - 1] += factor * slope * Q(j, 2 * j + 1);
            if (k > 0)
                next[j] -= table[k - 1][j] * Q(k, k + 1);
        }
    }
    for (unsigned axis = 0; axis < 3; ++axis) {
        const auto start = layout.r + layout.d + 32 * layout.n * axis + 8 * origin;
        for (unsigned k = 0; k < 8; ++k)
            for (unsigned j = 0; j <= k; ++j)
                put(data.required[3 + 8 * axis + k], start + j, table[k][j]);
    }
}
void required(PgDictionaryData& data, Layout layout) {
    const auto& graph = data.graph;
    const auto n = layout.n;
    for (unsigned i = 0; i < n + 2; ++i)
        for (unsigned j = 0; j < n + 2; ++j) {
            const auto col = i * (n + 2) + j;
            const auto t = greville(j, n);
            put(data.required[0], col, graph.x0 + graph.width * greville(i, n) + graph.sweep * t);
            put(data.required[1], col, t);
            for (auto& map : data.translation)
                put(map, col, 1);
        }
    put(data.required[2], layout.r - 1, 1);
    for (unsigned j = 0; j < 3; ++j)
        put(data.required[27 + j], layout.r + layout.d - 3 + j, 1);
    for (unsigned origin = 0; origin < layout.side; ++origin)
        curvature(data, layout, origin);
}
} // namespace

numeric::Result<PgDictionaryPlan> plan_dictionary(unsigned n, std::size_t height_terms,
                                                  PgLimits limits) noexcept try {
    const auto layout = plan(n, height_terms, limits);
    return PgDictionaryPlan{layout.capacity, layout.bytes};
} catch (Code c) {
    return std::unexpected(Failure(c, "pg.dictionary"));
}

numeric::Result<PgDictionary> PgDictionary::make(const PgGraph& graph, PgLimits limits,
                                                 const std::stop_token& stop) noexcept try {
    poll(stop);
    const auto layout = plan(graph.n, graph.height.size(), limits);
    PgDictionary result;
    auto& data = result.data_;
    data.original_columns = layout.base;
    data.cells.reserve(std::size_t{layout.side} * layout.side);
    for (unsigned s = 0; s < layout.side; ++s)
        for (unsigned t = 0; t < layout.side; ++t) {
            poll(stop);
            auto cell = pg_cell(graph, s, t, limits);
            if (!cell) {
                if (cell.error() == PgError::ResourceExceeded)
                    throw Code::ResourceExceeded;
                if (cell.error() == PgError::InvalidInput)
                    throw Code::InvalidInput;
                throw Code::RankUnresolved;
            }
            cell->columns.reserve(layout.capacity);
            data.cells.push_back(std::move(*cell));
        }
    data.graph = graph;
    anchors(data, layout, stop);
    required(data, layout);
    poll(stop);
    return result;
} catch (Code c) {
    return std::unexpected(Failure(c, "pg.dictionary"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.dictionary"));
} catch (...) {
    return std::unexpected(Failure(Code::RankUnresolved, "pg.dictionary"));
}
} // namespace uvlas::structure
