#include "structure/pg_rank_integer.hpp"

#include <limits>
#include <memory>
#include <utility>

namespace uvlas::structure::rank_detail {
namespace {
using Digit = std::uint32_t;
using Pair = std::pair<unsigned, Digit>;
struct Factor {
    unsigned candidate, pivot;
    Digit inverse;
    std::vector<Pair> lower, upper;
};
struct Discovery {
    std::vector<Factor> factors;
    std::vector<unsigned> prior;
    Digit p;
};
Digit mul(Digit a, Digit b, Digit p) {
    return static_cast<Digit>((std::uint64_t{a} * b) % p);
}
Digit subtract(Digit a, Digit b, Digit p) {
    return a >= b ? a - b : a + p - b;
}
Digit inverse(Digit a, Digit p) {
    Digit result = 1;
    for (auto n = p - 2; n != 0; n >>= 1) {
        if ((n & 1U) != 0)
            result = mul(result, a, p);
        a = mul(a, a, p);
    }
    return result;
}
Digit mod(const Int& a, Digit p) {
    const auto r = a % p;
    return static_cast<Digit>(r < 0 ? r + p : r);
}
// A nonzero pivot chain proves independence. Skipped columns are
// provisional until exact recovery against all original rows succeeds.
bool discover(const Matrix& m, Discovery& lu, Work& work) {
    const auto p = lu.p;
    for (const auto& e : m.scale)
        if (mod(e, p) == 0)
            return false;
    for (const auto& d : m.row_scale)
        if (mod(d, p) == 0)
            return false;
    const auto rows = m.row_scale.size();
    std::vector<unsigned> density(rows);
    for (const auto& col : m.columns)
        for (const auto& term : col)
            ++density[term.row];
    std::vector<Digit> column(rows);
    for (unsigned j = 0; j < m.columns.size(); ++j) {
        work.charge(2 * rows);
        std::ranges::fill(column, 0);
        for (const auto& [i, x] : m.columns[j])
            column[i] = mod(x, p);
        const auto prior = static_cast<unsigned>(lu.factors.size());
        lu.prior.push_back(prior);
        std::vector<Pair> upper;
        for (unsigned k = 0; k < prior; ++k) {
            const auto& f = lu.factors[k];
            const auto a = mul(column[f.pivot], f.inverse, p);
            if (a == 0)
                continue;
            upper.emplace_back(k, a);
            work.charge(f.lower.size());
            for (const auto& [i, b] : f.lower)
                column[i] = subtract(column[i], mul(a, b, p), p);
        }
        unsigned best = static_cast<unsigned>(rows);
        for (unsigned i = 0; i < rows; ++i)
            if (column[i] != 0 && (best == rows || density[i] < density[best]))
                best = i;
        if (best == rows)
            continue;
        if (j >= m.selectable)
            return false;
        Factor f{j, best, inverse(column[best], p), {}, std::move(upper)};
        for (unsigned i = 0; i < rows; ++i)
            if (column[i] != 0)
                f.lower.emplace_back(i, column[i]);
        lu.factors.push_back(std::move(f));
    }
    return !lu.factors.empty();
}
struct Square {
    std::vector<unsigned> index;
    std::vector<Int> bound;
    std::vector<std::vector<Term>> columns;
};
Square restrict_rows(const Matrix& m, Discovery& lu, Work& work) {
    const auto r = static_cast<unsigned>(lu.factors.size());
    Square a;
    a.index.assign(m.row_scale.size(), r);
    a.bound.resize(r);
    a.columns.resize(r);
    for (unsigned k = 0; k < r; ++k)
        a.index[lu.factors[k].pivot] = k;
    for (unsigned k = 0; k < r; ++k) {
        auto& factor = lu.factors[k];
        std::vector<Pair> lower;
        for (const auto& [i, x] : factor.lower)
            if (a.index[i] < r)
                lower.emplace_back(a.index[i], x);
        factor.lower = std::move(lower);
        const auto& col = m.columns[factor.candidate];
        work.charge(col.size());
        for (const auto& [i, x] : col) {
            const auto row = a.index[i];
            if (row == r)
                continue;
            a.bound[row] += abs(x);
            a.columns[k].push_back({row, x});
        }
    }
    return a;
}
// Solve the shared square system modulo p. Lower has the actual
// pivot diagonal, upper is unit triangular.
void solve(const Discovery& lu, const std::vector<Int>& rhs, std::vector<Digit>& digit,
           Work& work) {
    const auto p = lu.p;
    for (unsigned i = 0; i < rhs.size(); ++i)
        digit[i] = mod(rhs[i], p);
    for (unsigned k = 0; k < rhs.size(); ++k) {
        const auto& f = lu.factors[k];
        const auto a = mul(digit[k], f.inverse, p);
        if (a == 0)
            continue;
        work.charge(f.lower.size());
        for (const auto& [i, x] : f.lower)
            if (i != k)
                digit[i] = subtract(digit[i], mul(a, x, p), p);
        digit[k] = a;
    }
    for (auto k = rhs.size(); k > 0; --k) {
        const auto& f = lu.factors[k - 1];
        const auto a = digit[k - 1];
        if (a == 0)
            continue;
        work.charge(f.upper.size());
        for (const auto& [i, x] : f.upper)
            digit[i] = subtract(digit[i], mul(a, x, p), p);
    }
}
struct Fraction {
    Wide num = 0, den = 1;
};
// Only an exact, already proved column supplies a denominator hint. The
// candidate must still pass the full row proof before any weight is published.
struct Denominator {
    Wide scale = 1, max_num = 0, max_den = 0;
};
bool recover(Wide value, const Wide& modulus, Fraction& x, Work& work, const Denominator* hint) {
    if (hint) {
        value = product(value, hint->scale, work);
        work.charge(std::uint64_t{value.backend().size()} * modulus.backend().size());
        value %= modulus;
    }
    Wide a = modulus, b = 0, d = 1;
    while (hint ? value > hint->max_num : product(value, value, work) > modulus / 2) {
        work.charge(std::uint64_t{a.backend().size()} * value.backend().size());
        const Wide q = a / value;
        a %= value;
        std::swap(a, value);
        b -= product(q, d, work);
        std::swap(b, d);
    }
    if (d == 0 || (hint ? abs(d) > hint->max_den : product(d, d, work) > modulus / 2) ||
        gcd(value, abs(d)) != 1)
        return false;
    if (hint) {
        // The Euclidean pair is dead here. Reuse it for the gcd with D.
        a = value;
        b = hint->scale;
        while (b != 0) {
            work.charge(std::uint64_t{a.backend().size()} * b.backend().size());
            a %= b;
            std::swap(a, b);
        }
        const Wide& common = a;
        value = exact(value, common, work);
        d = product(d, exact(hint->scale, common, work), work);
    }
    x = {d < 0 ? -value : value, abs(d)};
    return true;
}
Rational fraction(const Wide& x, const Wide& y) {
    const Wide common = gcd(abs(x), y);
    return {mp::cpp_int(x / common), mp::cpp_int(y / common)};
}
struct Trial {
    const Matrix& matrix;
    const Discovery& lu;
    const Square& square;
    Work& work;
    std::vector<Wide> residual;
    Denominator* hint;
    // A nonzero integer projection modulo q disproves a provisional
    // reconstruction without forming an oversized common denominator.
    // Zero is inconclusive and always goes through the full exact proof.
    bool mismatch(unsigned j, const std::vector<Fraction>& y) {
        const Digit q = lu.p == 2147483647U ? 2147483629U : 2147483647U;
        const auto projection = [&](unsigned k) {
            Digit sum = 0;
            for (const auto& [row, x] : matrix.columns[k]) {
                work.charge(x.backend().size());
                const auto term = mul(row + 1, mod(x, q), q);
                sum = (sum + term) % q;
            }
            return sum;
        };
        const auto reduce = [&](const Wide& x) {
            work.charge(x.backend().size());
            const auto rem = x % q;
            return static_cast<Digit>(rem < 0 ? rem + q : rem);
        };
        Digit residual_mod = projection(j), denominator_mod = 1;
        work.charge(y.size());
        for (unsigned k = 0; k < y.size(); ++k) {
            if (y[k].num == 0)
                continue;
            const auto den = reduce(y[k].den);
            const auto rhs = mul(reduce(y[k].num), projection(lu.factors[k].candidate), q);
            residual_mod = subtract(mul(residual_mod, den, q), mul(denominator_mod, rhs, q), q);
            denominator_mod = mul(denominator_mod, den, q);
        }
        return residual_mod != 0;
    }
    bool prove(unsigned j, const std::vector<Fraction>& y, PgMap& weights) {
        Wide denominator = 1;
        // Reserve half the fixed slot for products and residual additions.
        // This guard only selects a rejection check. It never admits an
        // unchecked product or accepts a modular result as a proof.
        constexpr auto bits = std::numeric_limits<Wide>::digits;
        bool checked = false;
        for (const auto& x : y) {
            if (hint && !checked && mp::msb(denominator) + mp::msb(x.den) + 2 > bits) {
                if (mismatch(j, y))
                    return false;
                checked = true;
            }
            include(denominator, x.den, work);
        }
        if (hint && !checked && mp::msb(denominator) >= bits / 2 && mismatch(j, y))
            return false;
        work.charge(residual.size());
        std::ranges::fill(residual, 0);
        for (const auto& [row, x] : matrix.columns[j])
            residual[row] = product(Wide(x), denominator, work);
        for (unsigned k = 0; k < y.size(); ++k) {
            if (y[k].num == 0)
                continue;
            const Wide n = product(y[k].num, exact(denominator, y[k].den, work), work);
            const auto candidate = lu.factors[k].candidate;
            for (const auto& [row, x] : matrix.columns[candidate])
                residual[row] -= product(Wide(x), n, work);
        }
        if (std::ranges::any_of(residual, [](const Wide& x) { return x != 0; }))
            return false;
        for (unsigned k = 0; k < y.size(); ++k) {
            if (y[k].num == 0)
                continue;
            const auto candidate = lu.factors[k].candidate;
            weights.push_back({k, fraction(product(y[k].num, Wide(matrix.scale[candidate]), work),
                                           product(y[k].den, Wide(matrix.scale[j]), work))});
        }
        if (hint)
            hint->scale = denominator;
        return true;
    }
    bool lift(unsigned j, PgMap& weights, unsigned& used) {
        const auto r = lu.factors.size();
        const auto prior = lu.prior[j];
        std::vector<Fraction> y(r);
        if (prior < r && lu.factors[prior].candidate == j) {
            y[prior].num = 1;
            return prove(j, y, weights);
        }
        std::vector<Int> rhs(r);
        auto bound = square.bound;
        for (const auto& [row, x] : matrix.columns[j]) {
            const auto i = square.index[row];
            if (i == r)
                continue;
            rhs[i] = x;
            if (abs(x) > bound[i])
                bound[i] = abs(x);
        }
        std::vector<Digit> digit(r);
        std::vector<Wide> residue(r);
        Wide modulus = 1;
        for (unsigned step = 1; step <= work.limits.digits; ++step) {
            work.charge(r);
            solve(lu, rhs, digit, work);
            for (unsigned k = 0; k < r; ++k)
                if (digit[k] != 0) {
                    residue[k] += product(modulus, Wide(digit[k]), work);
                    for (const auto& [i, x] : square.columns[k])
                        rhs[i] -= product(x, Int(digit[k]), work);
                }
            for (unsigned k = 0; k < r; ++k) {
                rhs[k] = exact(rhs[k], Int(lu.p), work);
                if (abs(rhs[k]) > bound[k])
                    throw Code::RankUnresolved;
            }
            modulus = product(modulus, Wide(lu.p), work);
            if ((step & (step - 1)) != 0)
                continue;
            bool later_pivot = false;
            const auto attempt = [&](const Denominator* scale) {
                for (unsigned k = 0; k < r; ++k) {
                    if (k >= prior && residue[k] != 0) {
                        later_pivot = true;
                        return false;
                    }
                    if (!recover(residue[k], modulus, y[k], work, scale))
                        return false;
                }
                return prove(j, y, weights);
            };
            bool valid = attempt(nullptr);
            if (later_pivot)
                return false;
            if (!valid && hint && step > work.limits.digits / 2 && hint->scale > 1 &&
                hint->scale < modulus) {
                // Restore D*y rather than y. Reserve roughly a quarter of
                // the modulus bits for denominator factors missing from D.
                hint->max_den = Wide(1) << (mp::msb(modulus) / 4);
                hint->max_num = (modulus / 2) >> (mp::msb(modulus) / 4);
                valid = attempt(hint);
            }
            if (valid) {
                used = std::max(used, step);
                return true;
            }
        }
        return false;
    }
};
void publish(const Matrix& m, const Discovery& lu, PgRankData& out, Work& work) {
    out.prime = lu.p;
    for (const auto& f : lu.factors) {
        const auto j = f.candidate;
        out.selected.push_back(j);
        out.pivot_rows.push_back(f.pivot);
        if (j < 33)
            ++out.required_rank;
        bool c = false, rp = false;
        auto& b = out.basis.emplace_back();
        b.reserve(m.columns[j].size());
        for (const auto& [i, x] : m.columns[j]) {
            if (out.rows[i].field == PgField::C)
                c = true;
            else
                rp = true;
            b.push_back(
                {i, fraction(Wide(x), product(Wide(m.row_scale[i]), Wide(m.scale[j]), work))});
        }
        if (c == rp)
            throw Code::RankUnresolved;
        if (c)
            ++out.quadratic_rank;
    }
}
} // namespace
void certify(const Matrix& m, PgRankData& out, Work& work) {
    std::unique_ptr<Denominator> hint;
    if (work.limits.denominator_bytes) {
        if (work.limits.denominator_bytes < sizeof(Denominator))
            throw Code::ResourceExceeded;
        hint = std::make_unique<Denominator>();
    }
    constexpr std::array<Digit, 4> primes{2147483647U, 2147483629U, 2147483587U, 2147483579U};
    for (unsigned attempt = 0; attempt < work.limits.primes; ++attempt) {
        if (hint)
            hint->scale = 1;
        Discovery lu{{}, {}, primes[attempt]};
        if (!discover(m, lu, work))
            continue;
        const auto square = restrict_rows(m, lu, work);
        Trial trial{m, lu, square, work, std::vector<Wide>(m.row_scale.size()), hint.get()};
        std::vector<PgMap> coordinates(m.columns.size());
        unsigned used = 0;
        bool valid = true;
        for (unsigned j = 0; j < m.columns.size(); ++j) {
            if (!trial.lift(j, coordinates[j], used)) {
                valid = false;
                break;
            }
        }
        if (!valid)
            continue;
        publish(m, lu, out, work);
        out.coordinates = std::move(coordinates);
        out.digits = used;
        return;
    }
    throw Code::RankUnresolved;
}
} // namespace uvlas::structure::rank_detail
namespace uvlas::structure {
std::uint64_t PgRank::denominator_bytes() noexcept {
    return sizeof(rank_detail::Denominator);
}
} // namespace uvlas::structure
