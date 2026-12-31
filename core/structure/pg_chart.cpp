#include "structure/pg_chart_detail.hpp"
#include "structure/pg_initial.hpp"

#include <chrono>
#include <numeric>
#include <tuple>
#include <utility>

namespace uvlas::structure {
namespace {
using namespace chart_detail;
using Clock = std::chrono::steady_clock;

std::vector<std::size_t> order(const PgGlobalData& g, Work& work) {
    storage<std::size_t>(work, g.original.size());
    std::vector<std::size_t> rows(g.original.size());
    std::iota(rows.begin(), rows.end(), std::size_t{});
    const auto key = [&](std::size_t i) {
        const auto& x = g.original[i];
        return std::tuple{x.right.has_value(), x.physical, x.ordinal};
    };
    std::ranges::sort(rows, [&](std::size_t a, std::size_t b) {
        work.charge();
        return key(a) < key(b);
    });
    return rows;
}
void subtract(PgMap& row, PgMap& next, const PgMap& upper, const Q& multiplier, Size capacity,
              Work& work) {
    next.clear();
    auto a = row.cbegin();
    auto b = upper.cbegin();
    constexpr auto end = std::numeric_limits<unsigned>::max();
    while (a != row.cend() || b != upper.cend()) {
        work.charge();
        const auto x = a != row.cend() ? a->column : end;
        const auto y = b != upper.cend() ? b->column : end;
        Q v = 0;
        if (x <= y)
            v = (a++)->weight;
        if (y <= x)
            v -= multiplier * (b++)->weight;
        if (v == 0)
            continue;
        work.check(v);
        if (next.size() >= capacity)
            throw Code::ResourceExceeded;
        next.push_back({std::min(x, y), std::move(v)});
    }
    row.swap(next);
}
void factor(PgChartData& out, const PgGlobalData& g, const PgChartLimits& limits, Work& work) {
    const auto n = g.columns;
    auto& info = out.preparation;
    info.nonzeros = g.terms.size();
    info.pivot_capacity = std::min<Size>({limits.pivots, n, g.original.size()});
    info.row_capacity = std::min<Size>(n, limits.row_terms);
    info.factor_capacity = std::min(limits.factor_terms, info.pivot_capacity * n);
    storage<PgPivot>(work, info.pivot_capacity);
    storage<Size>(work, n);
    storage<unsigned char>(work, n);
    out.pivots.reserve(info.pivot_capacity);
    std::vector<Size> physical(n);
    std::vector<unsigned char> fixed(n);
    for (const auto& block : g.blocks) {
        work.charge(block.columns);
        std::fill_n(physical.begin() + block.offset, block.columns, block.physical);
    }
    PgMap row, next, lower;
    if (!g.original.empty()) {
        storage<PgWeight>(work, 2 * info.row_capacity + info.pivot_capacity, 1);
        row.reserve(info.row_capacity);
        next.reserve(info.row_capacity);
        lower.reserve(info.pivot_capacity);
    }
    Identity id{work, {}};
    id.word(1);
    id.hash.update(g.id.data(), g.id.size());
    for (const auto i : order(g, work)) {
        const auto original = g.entries(i);
        if (original.size() > info.row_capacity)
            throw Code::ResourceExceeded;
        for (const auto& t : original)
            work.check(t.weight);
        row.assign(original.begin(), original.end());
        lower.clear();
        for (unsigned j = 0; j < out.pivots.size() && !row.empty(); ++j) {
            work.charge();
            const auto& p = out.pivots[j];
            const auto a = std::ranges::lower_bound(row, p.column, {}, &PgWeight::column);
            if (a == row.end() || a->column != p.column)
                continue;
            const Q m = a->weight / p.upper[p.diagonal].weight;
            work.check(m);
            lower.push_back({j, m});
            subtract(row, next, p.upper, m, info.row_capacity, work);
        }
        if (row.empty())
            continue;
        const Size terms = lower.size() + row.size();
        if (out.pivots.size() >= info.pivot_capacity ||
            terms > info.factor_capacity - info.factor_terms)
            throw Code::ResourceExceeded;
        // Rows are sorted by global offset. For equal physical IDs the first
        // entry is already the smallest local column in that patch.
        const auto lead = std::ranges::min_element(row, [&](const PgWeight& a, const PgWeight& b) {
            work.charge();
            return physical[a.column] < physical[b.column];
        });
        const auto column = lead->column;
        fixed[column] = 1;
        const auto diagonal = static_cast<std::size_t>(lead - row.begin());
        storage<PgWeight>(work, terms, 1);
        out.pivots.push_back({i, column, diagonal, lower, row});
        info.factor_terms += terms;
        id.word(i);
        id.word(column);
    }
    info.rank = out.pivots.size();
    storage<unsigned>(work, n - info.rank);
    out.free_columns.reserve(n - info.rank);
    for (unsigned j = 0; j < n; ++j) {
        work.charge();
        if (!fixed[j])
            out.free_columns.push_back(j);
    }
    out.id = digest(id);
}
// Accumulate a sparse product in the same row order as add(). Reduction
// can wait until the next pivot consumes the sum or an unreduced pair
// touches the width limit. In either case the exact reduced numerator
// and denominator determine whether the original bit budget is met.
class SparseSum {
    using Integer = boost::multiprecision::cpp_int;
    Integer num_{}, den_{1};
    bool exceeds(Size limit) const {
        return boost::multiprecision::msb(den_) >= limit ||
               (num_ && boost::multiprecision::msb(abs(num_)) >= limit);
    }

public:
    void set(const Q& q) {
        num_ = numerator(q);
        den_ = denominator(q);
    }
    void add_product(const Q& x, const Q& weight, Work& work) {
        work.charge();
        if (!x || !weight)
            return;
        const Integer a = numerator(x) * numerator(weight);
        const Integer b = denominator(x) * denominator(weight);
        if (!num_) {
            num_ = a;
            den_ = b;
        } else if (den_ == b) {
            num_ += a;
        } else if (den_ % b == 0) {
            num_ += a * (den_ / b);
        } else {
            const Integer common = boost::multiprecision::gcd(den_, b);
            const Integer factor = b / common;
            num_ *= factor;
            num_ += a * (den_ / common);
            den_ *= factor;
        }
        if (exceeds(work.cap.integer_bits)) {
            set(value());
            if (exceeds(work.cap.integer_bits))
                throw Code::ResourceExceeded;
        }
    }
    Q value() const {
        return Q(num_, den_);
    }
};
using SparseRow = std::array<SparseSum, 3>;
static_assert(sizeof(SparseRow) <= sizeof(PgTriple));
inline void accumulate(SparseRow& row, const PgTriple& x, const Q& weight, Work& work) {
    work.check(weight);
    for (unsigned i = 0; i < 3; ++i)
        row[i].add_product(x[i], weight, work);
}
inline PgTriple reduce(const SparseRow& row) {
    return {row[0].value(), row[1].value(), row[2].value()};
}

enum class Mode : std::uint8_t { Fixed, Homogeneous, Supplied };
PgValues solve(const PgGlobalData& g, const PgChartData& d, Mode mode, const PgChartInput* r,
               const PgChartInput* rhs, Work& work) {
    check(g, work);
    if (r)
        validate(*r, d.id, d.free_columns.size(), work);
    if (rhs)
        validate(*rhs, d.id, g.original.size(), work);
    const auto target = [&](std::size_t i) -> PgTriple {
        if (mode == Mode::Homogeneous)
            return {};
        if (rhs)
            return rhs->values[i];
        for (const auto& x : g.original[i].row.rhs)
            work.check(x);
        return g.original[i].row.rhs;
    };
    storage<PgTriple>(work, g.columns, 3);
    PgValues q(g.columns);
    if (r)
        for (std::size_t j = 0; j < d.free_columns.size(); ++j)
            q[d.free_columns[j]] = r->values[j];
    // Use pivot locations as temporary storage for L^-1 c_s.
    for (const auto& p : d.pivots) {
        auto& x = q[p.column];
        x = target(p.original);
        if (!p.lower.empty()) {
            SparseRow row;
            for (unsigned a = 0; a < 3; ++a)
                row[a].set(x[a]);
            for (const auto& t : p.lower)
                accumulate(row, q[d.pivots[t.column].column], -t.weight, work);
            x = reduce(row);
        }
    }
    for (auto j = d.pivots.size(); j-- > 0;) {
        const auto& p = d.pivots[j];
        auto& x = q[p.column];
        if (p.upper.size() > 1) {
            SparseRow row;
            for (unsigned a = 0; a < 3; ++a)
                row[a].set(x[a]);
            for (const auto& t : p.upper)
                if (t.column != p.column)
                    accumulate(row, q[t.column], -t.weight, work);
            x = reduce(row);
        }
        for (auto& v : x) {
            v /= p.upper[p.diagonal].weight;
            work.check(v);
        }
    }
    for (std::size_t i = 0; i < g.original.size(); ++i) {
        SparseRow row;
        work.charge();
        for (const auto& term : g.entries(i))
            accumulate(row, q[term.column], term.weight, work);
        if (reduce(row) != target(i)) {
            Failure error(Code::InvalidInput, "pg.chart.incompatible_rhs");
            error.id = numeric::PhysicalId{g.original[i].physical};
            error.component = static_cast<numeric::Index>(i);
            throw error;
        }
    }
    work.charge(0);
    return q;
}
} // namespace
numeric::Result<PgFixedInitial> initial_on_chart(const PgSparseChart& chart, PgChartInput position,
                                                 PgChartInput velocity,
                                                 std::span<const PgPatchIncrement> increments,
                                                 PgTraceLimits cap,
                                                 const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{cap, stop};
        const auto& g = chart.equations().data();
        const auto& d = chart.data();
        check(g, work);
        if (increments.size() != g.blocks.size())
            throw Code::InvalidInput;
        for (std::size_t i = 0; i < increments.size(); ++i) {
            const auto& block = g.blocks[i];
            const auto& item = increments[i];
            if (item.physical != block.physical)
                throw Code::InvalidInput;
            validate({item.basis, item.field.displacement}, block.basis, block.columns, work);
            validate({item.basis, item.field.velocity}, block.basis, block.columns, work);
        }
        auto q = solve(g, d, Mode::Fixed, &position, nullptr, work);
        auto v = solve(g, d, Mode::Homogeneous, &velocity, nullptr, work);
        for (std::size_t i = 0; i < increments.size(); ++i) {
            const auto& block = g.blocks[i];
            const auto& field = increments[i].field;
            for (unsigned j = 0; j < block.columns; ++j) {
                add(q[block.offset + j], field.displacement[j], 1, work);
                add(v[block.offset + j], field.velocity[j], 1, work);
            }
        }
        // Check the supplied dependent components before extracting free
        // coordinates. Solving again from just the free entries would hide errors.
        for (std::size_t i = 0; i < g.original.size(); ++i) {
            const auto& row = g.original[i];
            const bool bad_position = product(g, i, q, work) != row.row.rhs;
            if (bad_position || product(g, i, v, work) != PgTriple{}) {
                Failure failure(Code::InvalidInput,
                                bad_position ? "initial.position" : "initial.velocity");
                failure.id = numeric::PhysicalId{row.physical};
                failure.component = static_cast<numeric::Index>(i);
                throw failure;
            }
        }
        auto extract = [&](const PgValues& x) {
            storage<PgTriple>(work, d.free_columns.size(), 3);
            PgValues result;
            result.reserve(d.free_columns.size());
            for (auto j : d.free_columns) {
                work.charge();
                result.push_back(x[j]);
            }
            return result;
        };
        auto r = extract(q), u = extract(v);
        work.charge(0);
        return PgFixedInitial{d.id, std::move(q), std::move(v), std::move(r), std::move(u)};
    });
}
numeric::Result<PgSparseChart> PgSparseChart::prepare(PgGlobalConstraints&& input,
                                                      PgChartLimits limits,
                                                      const std::stop_token& stop) noexcept {
    return attempt([&] {
        const auto start = limits.measure_time ? Clock::now() : Clock::time_point{};
        Work work{limits.trace, stop};
        const auto& g = input.data();
        check(g, work);
        PgSparseChart chart;
        auto& d = chart.data_;
        factor(d, g, limits, work);
        (void)solve(g, d, Mode::Fixed, nullptr, nullptr, work);
        d.preparation.actions = work.actions;
        d.preparation.bytes = work.bytes;
        if (limits.measure_time)
            d.preparation.nanoseconds = static_cast<Size>(
                std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start).count());
        work.charge(0);
        chart.equations_ = std::move(input);
        return chart;
    });
}
numeric::Result<PgValues> PgSparseChart::position(PgChartInput r, PgTraceLimits limits,
                                                  const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        return solve(equations_.data(), data_, Mode::Fixed, &r, nullptr, work);
    });
}
numeric::Result<PgValues> PgSparseChart::tangent(PgChartInput r, PgTraceLimits limits,
                                                 const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        return solve(equations_.data(), data_, Mode::Homogeneous, &r, nullptr, work);
    });
}
numeric::Result<PgValues> PgSparseChart::lift(PgChartInput r, PgChartInput rhs,
                                              PgTraceLimits limits,
                                              const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        return solve(equations_.data(), data_, Mode::Supplied, &r, &rhs, work);
    });
}
namespace {
PgDual dual_load(const PgGlobalData& g, const PgChartData& d, PgChartInput f, PgTraceLimits limits,
                 const std::stop_token& stop, PgValues* support) {
    Work work{limits, stop};
    check(g, work);
    validate(f, d.id, g.columns, work);
    storage<PgTriple>(work, g.columns, 3);
    storage<PgTriple>(work, d.free_columns.size(), 3);
    storage<PgTriple>(work, g.original.size(), 3);
    std::vector<SparseRow> residual(g.columns);
    for (std::size_t i = 0; i < g.columns; ++i)
        for (unsigned k = 0; k < 3; ++k)
            residual[i][k].set(f.values[i][k]);
    PgDual out;
    out.lambda.resize(g.original.size());
    out.free_force.reserve(d.free_columns.size());
    for (const auto& p : d.pivots) {
        auto& x = out.lambda[p.original];
        for (unsigned k = 0; k < 3; ++k) {
            x[k] = residual[p.column][k].value() / p.upper[p.diagonal].weight;
            work.check(x[k]);
        }
        for (const auto& t : p.upper)
            if (t.column != p.column)
                accumulate(residual[t.column], x, -t.weight, work);
    }
    for (const auto j : d.free_columns) {
        work.charge();
        out.free_force.push_back(reduce(residual[j]));
    }
    for (auto j = d.pivots.size(); j-- > 0;) {
        const auto& p = d.pivots[j];
        for (const auto& t : p.lower)
            add(out.lambda[d.pivots[t.column].original], out.lambda[p.original], -t.weight, work);
    }
    work.charge(0);
    if (support) {
        // Every pivot and every free column has now been consumed.
        // Reuse the same column storage for the original constraint
        // transpose, independent of how the chart was factorized.
        Work replay{limits, stop};
        check(g, replay);
        validate({g.id, out.lambda}, g.id, g.original.size(), replay);
        storage<PgTriple>(replay, g.columns, 3);
        std::ranges::fill(residual, SparseRow{});
        for (std::size_t i = 0; i < out.lambda.size(); ++i)
            for (const auto& term : g.entries(i))
                accumulate(residual[term.column], out.lambda[i], term.weight, replay);
        support->reserve(g.columns);
        for (const auto& row : residual)
            support->push_back(reduce(row));
        replay.charge(0);
    }
    return out;
}
} // namespace
numeric::Result<PgDual> PgSparseChart::transpose(PgChartInput f, PgTraceLimits limits,
                                                 const std::stop_token& stop) const noexcept {
    return attempt([&] { return dual_load(equations_.data(), data_, f, limits, stop, nullptr); });
}
numeric::Result<PgReactions> PgSparseChart::reactions(PgChartInput f, PgTraceLimits limits,
                                                      const std::stop_token& stop) const noexcept {
    return attempt([&] {
        PgReactions out;
        out.dual = dual_load(equations_.data(), data_, f, limits, stop, &out.support);
        return out;
    });
}
} // namespace uvlas::structure
