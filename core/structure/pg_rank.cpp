#include "numeric/owned_array.hpp"
#include "structure/pg_rank_integer.hpp"

#include <new>
#include <stdexcept>

namespace uvlas::structure {
namespace {
using namespace rank_detail;
void candidates(const PgDictionaryData& d, PgRankData& out) {
    const auto& columns = d.cells.front().columns;
    auto& maps = out.maps;
    maps.insert(maps.end(), d.required.begin(), d.required.end());
    maps.insert(maps.end(), d.translation.begin(), d.translation.end());
    for (unsigned i = 0; i < columns.size(); ++i) {
        const auto& c = columns[i];
        out.source.push_back({c.kind, c.index, c.axis, c.origin, c.degree});
        maps.push_back({{i, 1}});
    }
    for (unsigned i = 0; i < d.original_columns; ++i) {
        PgMap kernel = {{i, 1}};
        for (const auto& term : d.extension[i])
            kernel.push_back({term.column, -term.weight});
        maps.push_back(std::move(kernel));
    }
}
constexpr std::array fields{&PgColumn::r, &PgColumn::p, &PgColumn::c};
Int scaled(const Rational& q, const Int& scale, Work& work) {
    return product(Int(numerator(q)), exact(scale, Int(denominator(q)), work), work);
}
// The trace lives on the entire background, even if no active cell
// touches s=0. Its rows are not equations in the activity quotient.
void anchors(const PgDictionaryData& d, const PgRankData& out, unsigned first, Work& work) {
    for (unsigned t = 0; t < 2 * d.graph.n; ++t)
        for (const auto field : fields) {
            const auto& cells = d.cells[t].columns;
            std::array<Int, 22> scales{};
            scales.fill(1);
            for (const auto& col : cells)
                for (const auto& [k, x] : col.*field)
                    include(scales.at(k.second), Int(denominator(x)), work);
            for (auto j = first; j < out.maps.size(); ++j) {
                work.charge();
                std::array<Int, 22> sums{};
                Int e = 1;
                for (const auto& w : out.maps[j])
                    include(e, Int(denominator(w.weight)), work);
                for (const auto& w : out.maps[j]) {
                    const auto multiplier = scaled(w.weight, e, work);
                    for (const auto& [key, x] : cells[w.column].*field) {
                        const auto y =
                            product(multiplier, scaled(x, scales.at(key.second), work), work);
                        sums.at(key.second) += key.first % 2 == 0 ? y : -y;
                    }
                }
                if (std::ranges::any_of(sums, [](const Int& x) { return x != 0; }))
                    throw Code::RankUnresolved;
            }
        }
}
template <class F>
void visit(const PgDictionaryData& d, const PgRankData& out, Work& work, F callback) {
    for (const auto& cell : d.cells) {
        if (out.area[cell.s * 2 * d.graph.n + cell.t] == 0)
            continue;
        for (unsigned i = 0; i < cell.columns.size(); ++i) {
            work.charge();
            for (unsigned f = 0; f < fields.size(); ++f)
                for (const auto& [power, x] : cell.columns[i].*fields[f])
                    callback(PgRow{static_cast<PgField>(f), cell.s, cell.t, power}, i, x);
        }
    }
}
Matrix normalize(const PgDictionaryData& d, PgRankData& out, Work& work) {
    Matrix m{};
    m.selectable = 33 + static_cast<unsigned>(out.source.size());
    anchors(d, out, m.selectable, work);
    std::map<PgRow, unsigned> indices;
    numeric::Array<unsigned> counts(out.source.size());
    visit(d, out, work, [&](PgRow key, unsigned i, const Rational&) {
        work.charge();
        indices.try_emplace(key, 0);
        ++counts[i];
    });
    for (auto& [key, row] : indices) {
        row = static_cast<unsigned>(out.rows.size());
        out.rows.push_back(key);
    }
    const auto rows = out.rows.size();
    if (rows == 0 || rows > 23296)
        throw Code::RankUnresolved;
    m.row_scale.assign(rows, 1);
    visit(d, out, work, [&](PgRow key, unsigned, const Rational& x) {
        include(m.row_scale[indices.at(key)], Int(denominator(x)), work);
    });
    numeric::Array<numeric::Array<Term>> a(counts.size());
    for (unsigned i = 0; i < a.size(); ++i)
        a[i].reserve(counts[i]);
    visit(d, out, work, [&](PgRow key, unsigned i, const Rational& x) {
        const auto row = indices.at(key);
        a[i].push_back({row, scaled(x, m.row_scale[row], work)});
    });
    numeric::Array<Int> buffer(rows);
    m.columns.resize(out.maps.size());
    m.scale.assign(out.maps.size(), 1);
    for (unsigned j = 0; j < out.maps.size(); ++j) {
        work.charge(rows);
        auto& e = m.scale[j];
        std::size_t terms = 0;
        for (const auto& w : out.maps[j]) {
            include(e, Int(denominator(w.weight)), work);
            terms += counts[w.column];
        }
        auto& column = m.columns[j];
        column.reserve(std::min(terms, rows));
        for (const auto& w : out.maps[j]) {
            const auto factor = scaled(w.weight, e, work);
            for (const auto& [row, x] : a[w.column])
                buffer[row] += product(x, factor, work);
        }
        for (unsigned row = 0; row < rows; ++row)
            if (buffer[row] != 0) {
                column.push_back({row, buffer[row]});
                buffer[row] = 0;
            }
    }
    return m;
}
} // namespace
numeric::Result<PgRank> PgRank::make(const PgDictionary& dictionary,
                                     std::span<const PgPoint> polygon, PgRankLimits limits,
                                     const std::stop_token& stop) noexcept try {
    rank_detail::Work work{limits, stop};
    work.charge();
    const auto& d = dictionary.data();
    if (d.cells.empty() || limits.digits > 128 || limits.primes > 4)
        throw numeric::Code::InvalidInput;
    if (limits.primes == 0 || limits.digits == 0)
        throw numeric::Code::ResourceExceeded;
    PgRank result;
    auto& out = result.data_;
    out.graph = d.graph;
    partition(out, polygon, work);
    candidates(d, out);
    const auto matrix = normalize(d, out, work);
    certify(matrix, out, work);
    work.charge();
    out.actions = work.used;
    return result;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "pg.rank"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "pg.rank"));
} catch (const std::overflow_error&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "pg.rank"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "pg.rank"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::RankUnresolved, "pg.rank"));
}
} // namespace uvlas::structure
