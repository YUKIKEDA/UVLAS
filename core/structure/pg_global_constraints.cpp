#include "structure/pg_chart_detail.hpp"

#include <set>
#include <utility>

namespace uvlas::structure {
namespace {
using namespace chart_detail;
constexpr auto max_columns = std::numeric_limits<unsigned>::max();
void patch_table(PgGlobalData& d, std::span<const PgGlobalPatch> patches, Identity& id) {
    Work& work = id.work;
    if (patches.empty())
        throw Code::InvalidInput;
    storage<PgBlock>(work, patches.size());
    storage<Size>(work, patches.size());
    d.blocks.reserve(patches.size());
    id.word(patches.size());
    std::set<Size> used;
    for (const auto& p : patches) {
        work.charge();
        if (!used.insert(p.physical).second)
            throw Code::InvalidInput;
        const auto hash = identity({p.transform, p.partition, p.frame, {}, {}}, work);
        const auto n = p.transform.basis().selected.size();
        if (n > max_columns - d.columns)
            throw Code::ResourceExceeded;
        d.blocks.push_back({p.physical, hash, d.columns, static_cast<unsigned>(n)});
        id.word(p.physical);
        id.hash.update(hash.data(), hash.size());
        id.word(n);
        d.columns += static_cast<unsigned>(n);
    }
}
void hash_piece(Identity& id, const PgTracePiece& piece) {
    const auto depth = [&](const PgDepth& d) {
        id.word(d.edge);
        for (const auto& x : d.lower)
            id.rational(x);
        for (const auto& x : d.upper)
            id.rational(x);
    };
    id.rational(piece.material.begin);
    id.rational(piece.material.end);
    depth(piece.left);
    id.word(piece.right.has_value());
    if (piece.right)
        depth(*piece.right);
    id.word(piece.overlap.has_value());
    if (piece.overlap) {
        id.rational(piece.overlap->begin);
        id.rational(piece.overlap->end);
    }
}
void append(PgGlobalData& d, const PgConstraintSource& source, Identity& id) {
    Work& work = id.work;
    const auto& t = source.trace.data();
    if (t.original.empty() || source.left >= d.blocks.size() ||
        (source.right && *source.right >= d.blocks.size()) ||
        source.right.has_value() != t.reference.right.has_value())
        throw Code::InvalidInput;
    const auto& l = d.blocks[source.left];
    const auto* r = source.right ? &d.blocks[*source.right] : nullptr;
    if (t.reference.left != l.basis || t.left_columns != l.columns ||
        (r && t.reference.right != r->basis) ||
        t.reference.values.size() != Size(l.columns) + (r ? r->columns : 0U))
        throw Code::StaleGeneration;
    id.word(source.physical);
    id.word(source.left);
    id.word(r != nullptr);
    if (source.right)
        id.word(*source.right);
    id.word(t.original.size());
    for (std::size_t i = 0; i < t.original.size(); ++i) {
        const auto& row = t.original[i];
        const auto& piece = t.pieces.at(row.piece);
        id.word(row.piece);
        id.word(static_cast<unsigned>(row.field));
        id.word(row.degree);
        id.word(row.normalized);
        id.rational(row.scale);
        for (const auto& x : row.rhs)
            id.rational(x);
        hash_piece(id, piece);
        d.original.push_back({source.physical, l.physical,
                              r ? std::optional<Size>(r->physical) : std::nullopt, i, piece, row});
        const auto& terms = t.normalized.at(row.normalized).terms;
        // The two ascending local ranges can alias when a patch occurs twice.
        const auto split = std::ranges::lower_bound(terms, l.columns, {}, &PgWeight::column);
        auto a = terms.begin(), b = split;
        while (a != split || b != terms.end()) {
            work.charge();
            const auto x = a != split ? l.offset + a->column : max_columns;
            if (b != terms.end() && !r)
                throw Code::InvalidInput;
            const auto y = b != terms.end() ? r->offset + (b->column - l.columns) : max_columns;
            Q w = 0;
            if (x <= y)
                w += (a++)->weight;
            if (y <= x)
                w += (b++)->weight;
            if (w == 0)
                continue;
            if (d.terms.size() >= work.cap.nonzeros)
                throw Code::ResourceExceeded;
            storage<PgWeight>(work, 1, 1);
            const auto column = std::min(x, y);
            d.terms.push_back({column, w * row.scale});
            id.word(column);
            id.rational(d.terms.back().weight);
        }
        id.word(max_columns);
        d.offsets.push_back(d.terms.size());
    }
}
PgValues action(const PgGlobalData& d, PgChartInput x, Work& work, bool residual) {
    check(d, work);
    validate(x, d.id, d.columns, work);
    storage<PgTriple>(work, d.original.size(), 3);
    PgValues y(d.original.size());
    for (std::size_t i = 0; i < y.size(); ++i) {
        y[i] = product(d, i, x.values, work);
        if (residual)
            add(y[i], d.original[i].row.rhs, -1, work);
    }
    work.charge(0);
    return y;
}
} // namespace
numeric::Result<PgGlobalConstraints>
PgGlobalConstraints::prepare(std::span<const PgGlobalPatch> patches,
                             std::span<const PgConstraintSource> sources, PgChartLimits limits,
                             const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.trace, stop};
        work.charge();
        if (patches.size() > limits.patches || sources.size() > limits.sources)
            throw Code::ResourceExceeded;
        PgGlobalConstraints result;
        auto& d = result.data_;
        Identity id{work, {}};
        id.word(1);
        patch_table(d, patches, id);
        id.word(sources.size());
        storage<std::pair<bool, Size>>(work, sources.size());
        std::set<std::pair<bool, Size>> used;
        Size rows = 0;
        constexpr Size maximum = std::numeric_limits<numeric::Index>::max() / 3;
        for (const auto& source : sources) {
            work.charge();
            if (!used.emplace(source.right.has_value(), source.physical).second)
                throw Code::InvalidInput;
            const auto n = source.trace.data().original.size();
            if (n > std::min(maximum, limits.trace.rows) - rows)
                throw Code::ResourceExceeded;
            rows += n;
        }
        storage<PgOriginal>(work, rows, 16);
        storage<std::size_t>(work, rows + 1);
        d.original.reserve(rows);
        d.offsets.reserve(rows + 1);
        d.offsets.push_back(0);
        for (const auto& source : sources)
            append(d, source, id);
        d.id = digest(id);
        work.charge(0);
        return result;
    });
}
numeric::Result<PgValues> PgGlobalConstraints::apply(PgChartInput x, PgTraceLimits limits,
                                                     const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        return action(data_, x, work, false);
    });
}
numeric::Result<PgValues>
PgGlobalConstraints::residual(PgChartInput x, PgTraceLimits limits,
                              const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        return action(data_, x, work, true);
    });
}
numeric::Result<PgValues>
PgGlobalConstraints::transpose(PgChartInput x, PgTraceLimits limits,
                               const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        check(data_, work);
        validate(x, data_.id, data_.original.size(), work);
        storage<PgTriple>(work, data_.columns, 3);
        PgValues y(data_.columns);
        for (std::size_t i = 0; i < x.values.size(); ++i)
            for (const auto& term : data_.entries(i))
                add(y[term.column], x.values[i], term.weight, work);
        work.charge(0);
        return y;
    });
}
} // namespace uvlas::structure
