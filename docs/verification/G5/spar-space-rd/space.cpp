// Standalone trace experiment. Build against the existing core operators.
#include "structure/pg_rank_integer.hpp"

#include <iostream>
#include <map>
#include <stdexcept>

namespace {
using namespace uvlas::structure;
using namespace rank_detail;
using Q = Rational;
using Column = std::map<PgRow, Q>;

PgGraph panel(unsigned i, unsigned j) {
    const Q length(3, 40), c = Q(2, 5) - i * length / 6;
    const Q w = c / (4 * length), a = c * j / 4, r = Q(j, 24);
    PgGraph g{2, 0, w, Q(0x1.74b49cf3902d4p-2) - r, {}};
    g.height[Power{1, 0}] = w * (c - 2 * a) / 5;
    g.height[Power{0, 1}] = Q(1, 25) + (-r * (c - 2 * a) - a / 6) / 5;
    g.height[Power{2, 0}] = -length * w * w / 5;
    if (j)
        g.height[Power{0, 2}] = length * r * (Q(1, 6) - r) / 5;
    g.height[Power{1, 1}] = length * w * (2 * r - Q(1, 6)) / 5;
    return g;
}

std::vector<Column> traces(const PgDictionaryData& d, unsigned side) {
    const Q z(-1, 150);
    std::vector<Column> traces(d.cells.front().columns.size());
    for (const auto& cell : d.cells) {
        if (cell.s != side)
            continue;
        for (unsigned j = 0; j < cell.columns.size(); ++j) {
            const auto& col = cell.columns[j];
            auto add = [&](PgField field, const Coefficients& coeff, const Q& factor) {
                for (const auto& [key, x] : coeff)
                    traces[j][PgRow{field, cell.s, cell.t, key}] += x * factor;
            };
            add(PgField::R, col.r, 1);
            add(PgField::P, col.p, z);
            add(PgField::R, col.c, z * z / 2);
        }
    }
    return traces;
}

void verify(const std::vector<Column>& cols, const PgRankData& basis) {
    for (std::size_t j = 0; j < cols.size(); ++j) {
        Column residual = cols[j];
        for (const auto& term : basis.coordinates.at(j))
            for (const auto& [key, x] : cols.at(basis.selected.at(term.column)))
                residual[key] -= x * term.weight;
        for (const auto& entry : residual)
            if (entry.second != 0)
                throw std::runtime_error("nonzero rational residual");
    }
}

void run(unsigned i, unsigned j) {
    const auto dictionary =
        PgDictionary::make(panel(i, j), {21, 933, 10000000, 1000000, 2000000000});
    if (!dictionary)
        throw dictionary.error().code;
    const auto cols = traces(dictionary->data(), j ? 0U : 3U);
    std::map<PgRow, unsigned> id;
    for (const auto& col : cols)
        for (const auto& [key, x] : col)
            id.emplace(key, 0);
    PgRankData out;
    for (auto& [key, k] : id) {
        k = static_cast<unsigned>(out.rows.size());
        out.rows.push_back(key);
    }
    std::stop_token stop;
    Work work{{4, 16, 100000000000ULL, 128, 4, PgRank::denominator_bytes()}, stop};
    Matrix matrix{};
    matrix.row_scale.assign(id.size(), 1);
    matrix.scale.assign(cols.size(), 1);
    matrix.selectable = static_cast<unsigned>(cols.size());
    for (const auto& col : cols)
        for (const auto& [key, x] : col)
            include(matrix.row_scale[id.at(key)], Int(denominator(x)), work);
    for (const auto& col : cols) {
        auto& target = matrix.columns.emplace_back();
        for (const auto& [key, x] : col) {
            const auto k = id.at(key);
            if (x != 0)
                target.push_back({k, product(exact(matrix.row_scale[k], Int(denominator(x)), work),
                                             Int(numerator(x)), work)});
        }
    }
    certify(matrix, out, work);
    verify(cols, out);
    const auto n = j ? 325U : 295U;
    if (out.basis.size() > n || out.basis.empty())
        throw std::runtime_error("rank");
    std::cout << cols.size() << "," << out.rows.size() << "," << n << "," << out.basis.size() << ","
              << n - out.basis.size() << "," << out.digits << "," << work.used << "\n";
}
} // namespace

int main(int argc, char** argv) {
    if (argc != 2)
        return 2;
    const auto index = std::stoul(argv[1]);
    if (index >= 32)
        return 2;
    const auto i = static_cast<unsigned>(index / 2), j = static_cast<unsigned>(index % 2);
    std::cout << i << "," << j << ",";
    try {
        run(i, j);
    } catch (const uvlas::numeric::Code& e) {
        std::cout << "code," << static_cast<int>(e) << "\n";
        return 1;
    } catch (const std::exception& e) {
        std::cout << "error," << e.what() << "\n";
        return 1;
    }
}
