#include "structure/pg_initial.hpp"

#include "structure/pg_trace_hash.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::structure {
namespace {
using namespace trace_detail;
using Vector = std::array<Q, 6>;
constexpr unsigned width = 22;
void require(bool valid, Code code = Code::InvalidInput) {
    if (!valid)
        throw code;
}
void accumulate(Q& dst, const Q& x, const Q& y, Work& work) {
    work.charge();
    if (x == 0 || y == 0)
        return;
    const Q v = x * y;
    work.check(v);
    dst += v;
    work.check(dst);
}
// Coefficients of ((2*cell+1+u)/(4*n))^degree, in ascending powers.
std::array<Q, width> powers(unsigned degree, unsigned cell, unsigned n, Work& work) {
    std::array<Q, width> a{};
    a[0] = 1;
    const Q shift(2 * cell + 1, 4 * n), scale(1, 4 * n);
    for (unsigned k = 0; k < degree; ++k) {
        for (unsigned j = k + 1; j > 0; --j) {
            a[j] = shift * a[j] + scale * a[j - 1];
            work.check(a[j]);
        }
        a[0] *= shift;
        work.check(a[0]);
    }
    return a;
}
struct Expansion {
    const PgRankData& b;
    Work& work;
    std::vector<Vector>& target;
    std::vector<PgTriple> scratch;
    Size terms = 0;
    void cell(const PgPolynomialField& field, unsigned s, unsigned t, bool global,
              unsigned offset) {
        constexpr std::array fields{&PgPolynomialField::r, &PgPolynomialField::p,
                                    &PgPolynomialField::c};
        constexpr std::array degrees{13U, 21U, 2U};
        for (unsigned f = 0; f < fields.size(); ++f) {
            const auto& list = field.*fields[f];
            work.charge();
            if (list.empty())
                continue;
            require(list.size() <= work.cap.nonzeros - terms, Code::ResourceExceeded);
            terms += list.size();
            std::array<bool, width * width> seen{};
            std::ranges::fill(scratch, PgTriple{});
            work.charge(scratch.size());
            for (const auto& term : list) {
                const auto [x, y] = term.powers;
                require(x <= degrees[f] && y <= degrees[f] - x);
                require(!seen[x * width + y]);
                seen[x * width + y] = true;
                for (const auto& q : term.value)
                    work.check(q);
                if (!global) {
                    scratch[x * width + y] = term.value;
                    continue;
                }
                const auto u = powers(x, s, b.graph.n, work), v = powers(y, t, b.graph.n, work);
                for (unsigned i = 0; i <= x; ++i)
                    for (unsigned j = 0; j <= y; ++j) {
                        const Q factor = u[i] * v[j];
                        work.check(factor);
                        for (unsigned k = 0; k < 3; ++k)
                            accumulate(scratch[i * width + j][k], factor, term.value[k], work);
                    }
            }
            for (unsigned i = 0; i < width; ++i)
                for (unsigned j = 0; j < width; ++j) {
                    const auto& value = scratch[i * width + j];
                    if (value == PgTriple{})
                        continue;
                    const PgRow row{static_cast<PgField>(f), s, t, {i, j}};
                    const auto it = std::ranges::lower_bound(b.rows, row);
                    require(it != b.rows.end() && *it == row);
                    auto& out = target[static_cast<std::size_t>(it - b.rows.begin())];
                    std::ranges::copy(value, out.begin() + offset);
                }
        }
    }
    void expand(const PgInitialField& input, unsigned offset) {
        const auto side = 2 * b.graph.n;
        if (const auto* global = std::get_if<PgPolynomialField>(&input)) {
            for (unsigned s = 0; s < side; ++s)
                for (unsigned t = 0; t < side; ++t) {
                    work.charge();
                    if (b.area.at(s * side + t) > 0)
                        cell(*global, s, t, true, offset);
                }
            return;
        }
        const auto* cells = std::get_if<std::vector<PgCellField>>(&input);
        require(cells && cells->size() <= b.area.size());
        work.reserve<unsigned char>(b.area.size());
        std::vector<unsigned char> used(b.area.size());
        for (const auto& local : *cells) {
            require(local.s < side && local.t < side);
            const auto index = local.s * side + local.t;
            require(!used.at(index) && b.area[index] > 0);
            used[index] = 1;
            cell(local.field, local.s, local.t, false, offset);
        }
        for (std::size_t i = 0; i < used.size(); ++i) {
            work.charge();
            require((b.area[i] > 0) == (used[i] != 0));
        }
    }
};
void subtract(Vector& dst, const Q& factor, const Vector& src, Work& work) {
    for (unsigned k = 0; k < 6; ++k)
        accumulate(dst[k], -factor, src[k], work);
}
void divide(Vector& v, const Q& diagonal, Work& work) {
    require(diagonal != 0, Code::RankUnresolved);
    for (auto& x : v) {
        x /= diagonal;
        work.check(x);
    }
}
// Use the same nonsingular minor as rank certification. Solve all six
// right sides together, then independently verify every original row.
std::vector<Vector> solve(const PgRankData& b, std::vector<Vector>& target, Work& work) {
    const auto n = b.basis.size();
    require(n && n == b.pivot_rows.size(), Code::RankUnresolved);
    require(n <= std::numeric_limits<Size>::max() / n && n * n <= work.cap.nonzeros,
            Code::ResourceExceeded);
    work.reserve<Q>(n * n);
    work.reserve<Size>(b.rows.size());
    work.reserve<Vector>(n);
    std::vector<Q> a(n * n);
    std::vector<Size> index(b.rows.size(), n);
    std::vector<Vector> x(n);
    for (std::size_t i = 0; i < n; ++i) {
        const auto row = b.pivot_rows[i];
        index.at(row) = i;
        x[i] = target.at(row);
    }
    for (std::size_t j = 0; j < n; ++j)
        for (const auto& w : b.basis[j]) {
            work.check(w.weight);
            const auto i = index.at(w.column);
            if (i < n)
                a[i * n + j] = w.weight;
        }
    for (std::size_t k = 0; k < n; ++k) {
        const auto& pivot = a[k * n + k];
        require(pivot != 0, Code::RankUnresolved);
        for (std::size_t i = k + 1; i < n; ++i) {
            work.charge();
            if (a[i * n + k] == 0)
                continue;
            const Q factor = a[i * n + k] / pivot;
            work.check(factor);
            for (std::size_t j = k + 1; j < n; ++j)
                accumulate(a[i * n + j], -factor, a[k * n + j], work);
            subtract(x[i], factor, x[k], work);
        }
    }
    for (auto i = n; i-- > 0;) {
        for (auto j = i + 1; j < n; ++j)
            subtract(x[i], a[i * n + j], x[j], work);
        divide(x[i], a[i * n + i], work);
    }
    for (std::size_t j = 0; j < n; ++j)
        for (const auto& w : b.basis[j])
            subtract(target.at(w.column), w.weight, x[j], work);
    for (const auto& row : target) {
        work.charge();
        require(row == Vector{});
    }
    return x;
}
} // namespace
numeric::Result<PgInitialIncrement> initial_increment(const PgTransform& transform,
                                                      const PgInitialField& displacement,
                                                      const PgInitialField& velocity,
                                                      PgTraceLimits cap,
                                                      const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{cap, stop};
        work.charge();
        const auto& b = transform.basis();
        require(b.rows.size() <= cap.rows, Code::ResourceExceeded);
        work.reserve<Vector>(b.rows.size());
        work.reserve<PgTriple>(width * width);
        std::vector<Vector> target(b.rows.size());
        Expansion expansion{b, work, target, std::vector<PgTriple>(width * width)};
        expansion.expand(displacement, 0);
        expansion.expand(velocity, 3);
        auto x = solve(b, target, work);
        const auto n = x.size();
        work.reserve<PgTriple>(2 * n);
        PgInitialIncrement out{PgValues(n), PgValues(n)};
        const boost::multiprecision::cpp_int scale = boost::multiprecision::cpp_int(1)
                                                     << transform.bits();
        const auto units = transform.units();
        require(units.size() == n * (n + 1) / 2, Code::RankUnresolved);
        for (auto j = n; j-- > 0;) {
            const auto base = j * (j + 1) / 2;
            auto weight = [&](std::size_t i) {
                const auto num = boost::multiprecision::cpp_int(units[base + i]);
                const Q q(num, scale);
                work.check(q);
                return q;
            };
            divide(x[j], weight(j), work);
            for (std::size_t i = 0; i < j; ++i)
                subtract(x[i], weight(i), x[j], work);
            for (unsigned k = 0; k < 3; ++k) {
                out.displacement[j][k] = std::move(x[j][k]);
                out.velocity[j][k] = std::move(x[j][3 + k]);
            }
        }
        return out;
    });
}
numeric::Result<PgPatchIncrement> initial_increment(const PgGlobalPatch& patch,
                                                    const PgInitialField& displacement,
                                                    const PgInitialField& velocity,
                                                    PgTraceLimits cap,
                                                    const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{cap, stop};
        const auto id = identity({patch.transform, patch.partition, patch.frame, {}, {}}, work);
        cap.actions -= work.actions;
        cap.bytes -= work.bytes;
        auto result = initial_increment(patch.transform, displacement, velocity, cap, stop);
        if (!result)
            throw result.error();
        return PgPatchIncrement{patch.physical, id, std::move(*result)};
    });
}
} // namespace uvlas::structure
