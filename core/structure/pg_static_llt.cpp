#include "structure/pg_static_llt.hpp"

#include "numeric/owned_array.hpp"
#include "structure/pg_trace_detail.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::structure::shell {
namespace {
using namespace trace_detail;
using Z = PlateInteger;
constexpr unsigned bits = 192;
struct Entry {
    unsigned column;
    Z value;
};
using Row = numeric::Array<Entry>;
using Factor = numeric::Array<Row>;
void inspect(const Z& x, const Work& work) {
    if (x != 0 && boost::multiprecision::msb(abs(x)) >= work.cap.integer_bits)
        throw Code::ResourceExceeded;
}
Size index(unsigned i, unsigned j) {
    const Size hi = std::max(i, j);
    return hi * (hi + 1) / 2 + std::min(i, j);
}
// Left-looking Cholesky. Only previously formed nonzero columns enter an
// intersection. Integer products and sums are exact on the squared grid.
void factor(const PlateSystem& system, Factor& lower, bool certify, Work& work) {
    const auto n = system.order;
    const Z scale = numerator(system.scale) << (2 * bits);
    const Z den = denominator(system.scale);
    const Z cushion = Z(1) << (bits + 80);
    const Q eta = n * system.tangent_error;
    const Z shift =
        certify ? Z((numerator(eta) << (2 * bits)) / denominator(eta) + (cushion + 1) * n + 1)
                : Z(0);
    inspect(scale, work);
    inspect(shift, work);
    for (unsigned i = 0; i < n; ++i) {
        auto& row = lower[i];
        row.clear();
        for (unsigned j = 0; j <= i; ++j) {
            work.charge(1 + row.size() + lower[j].size());
            const auto& center = system.tangent[index(i, j)];
            inspect(center, work);
            Z x = center * scale / den;
            if (i == j)
                x -= shift;
            auto other = lower[j].begin();
            for (const auto& a : row) {
                while (other != lower[j].end() && other->column < a.column)
                    ++other;
                if (other == lower[j].end())
                    break;
                if (other->column == a.column)
                    x -= a.value * other->value;
            }
            inspect(x, work);
            if (i == j && x <= 0)
                throw Code::FactorizationFailed;
            if (x == 0)
                continue;
            Z value;
            if (i == j)
                value = sqrt(x);
            else
                value = x / lower[j].back().value;
            // The local remainder IS the (i,j) entry of the factor residual.
            // Rounding K to this grid contributes <1 more unit. A strict
            // infinity bound n*(cushion+1) therefore certifies Kc-eta I.
            if (certify && abs(x - value * (i == j ? value : lower[j].back().value)) > cushion)
                throw Code::PrecisionUnresolved;
            if (value != 0 && boost::multiprecision::msb(abs(value)) >= 512)
                throw Code::ResourceExceeded;
            if (value != 0)
                row.push_back({j, std::move(value)});
        }
    }
}
PlateCorrection solve(const PlateSystem& system, std::span<const PgTriple> g,
                      const PlateLinear& limits, Work& work) {
    const unsigned n = system.order;
    const Size terms = Size(n) * (Size(n) + 1) / 2;
    if (!n || n % 3 != 0 || g.size() != n / 3 || system.tangent.size() != terms ||
        system.scale <= 0 || system.tangent_error < 0 || limits.absolute < 0 ||
        limits.relative < 0 || limits.backward < 0)
        throw Code::InvalidInput;
    if (n > work.cap.rows || terms > work.cap.nonzeros || work.cap.integer_bits < 2 * bits ||
        work.cap.integer_bits > std::numeric_limits<unsigned>::max())
        throw Code::ResourceExceeded;
    for (const auto* x : {&system.scale, &system.tangent_error, &limits.absolute, &limits.relative,
                          &limits.backward})
        work.check(*x);
    // Conservative fill, vector growth and limb storage for retained entries.
    // No dense lower factor is allocated. The same rows serve both passes.
    work.reserve<Row>(n);
    work.reserve<Z>(n);
    work.reserve<PgTriple>(g.size());
    const Size limb = (work.cap.integer_bits + 63) / 64 * 8;
    const Size width = 2 * (sizeof(Entry) + 4 * 64);
    if (n > (work.cap.bytes - work.bytes) / (12 * limb))
        throw Code::ResourceExceeded;
    work.reserve<unsigned char>(12 * limb * n);
    if (terms > (work.cap.bytes - work.bytes) / width)
        throw Code::ResourceExceeded;
    work.reserve<unsigned char>(terms * width);
    if (!numeric::LimbBudget::admit(work.bytes))
        throw Code::ResourceExceeded;
    Factor lower(n);
    factor(system, lower, true, work);
    factor(system, lower, false, work);
    Q norm = 0;
    for (const auto& v : g)
        for (const auto& c : v) {
            work.check(c);
            norm = std::max(norm, Q(abs(c)));
        }
    numeric::Array<Z> x(n);
    PlateCorrection out{PgValues(g.size()), 0, 0, 0, work.bytes};
    for (unsigned i = 0; i < n; ++i) {
        work.charge(lower[i].size());
        out.nonzeros += lower[i].size();
        const Q rhs = norm == 0 ? Q(0) : Q(-g[i / 3][i % 3] / norm);
        x[i] = (numerator(rhs) << (2 * bits)) / denominator(rhs);
        for (const auto& e : lower[i])
            if (e.column < i)
                x[i] -= e.value * x[e.column];
        x[i] /= lower[i].back().value;
        inspect(x[i], work);
    }
    for (auto& v : x)
        v <<= bits;
    Z maximum = 0;
    for (auto i = n; i-- > 0;) {
        work.charge(lower[i].size());
        x[i] /= lower[i].back().value;
        inspect(x[i], work);
        for (const auto& e : lower[i])
            if (e.column < i)
                x[e.column] -= e.value * x[i];
        maximum = std::max(maximum, Z(abs(x[i])));
    }
    const Q unit = norm / (Z(1) << bits);
    for (unsigned i = 0; i < n; ++i) {
        work.charge(n);
        auto& delta = out.values[i / 3][i % 3];
        delta = x[i] * unit;
        work.check(delta);
        Z sum = 0;
        for (unsigned j = 0; j < n; ++j)
            sum += system.tangent[index(i, j)] * x[j];
        inspect(sum, work);
        const Q r = abs(g[i / 3][i % 3] + system.scale * sum * unit) +
                    system.tangent_error * n * maximum * unit;
        work.check(r);
        out.residual = std::max(out.residual, r);
    }
    // ||g|| is a lower bound on ||K|| ||x|| + ||g||.
    if (norm != 0)
        out.backward = out.residual / norm;
    if (out.residual > limits.absolute + limits.relative * norm || out.backward > limits.backward)
        throw Code::LinearUnconverged;
    return out;
}
} // namespace
numeric::Result<PlateCorrection> plate_correction(const PlateSystem& system,
                                                  std::span<const PgTriple> g,
                                                  const PlateLinear& limits, PgTraceLimits cap,
                                                  const std::stop_token& stop) noexcept {
    return trace_detail::attempt([&] {
        cap.bytes = std::min(cap.bytes, limits.bytes);
        trace_detail::Work work{cap, stop};
        work.charge();
        return solve(system, g, limits, work);
    });
}
} // namespace uvlas::structure::shell
