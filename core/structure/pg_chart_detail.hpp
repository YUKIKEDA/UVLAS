#pragma once
#include "structure/pg_chart.hpp"
#include "structure/pg_trace_hash.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::structure::chart_detail {
using namespace trace_detail;
template <class T>
void storage(Work& work, Size n, Size rationals = 0) {
    work.reserve<T>(n);
    if (n == 0 || rationals == 0)
        return;
    // Two variable-size integers per rational, allowing for rounded limbs
    // and capacity growth. Logical vector storage excludes allocator headers.
    const auto bits = work.cap.integer_bits;
    if (bits == 0 || bits > std::numeric_limits<Size>::max() - 63)
        throw Code::ResourceExceeded;
    const Size words = (bits + 63) / 64;
    if (words > (work.cap.bytes - work.bytes) / n / rationals / 64)
        throw Code::ResourceExceeded;
    work.reserve<unsigned char>(words * n * rationals * 64);
}
inline void check(const PgGlobalData& d, Work& work) {
    work.charge();
    if (d.blocks.empty() || d.columns == 0)
        throw Code::InvalidInput;
    if (d.original.size() > work.cap.rows || d.terms.size() > work.cap.nonzeros)
        throw Code::ResourceExceeded;
}
inline void validate(const PgChartInput& x, const PgTraceId& id, Size n, Work& work) {
    work.charge();
    if (x.id != id)
        throw Code::StaleGeneration;
    if (x.values.size() != n)
        throw Code::InvalidInput;
    for (const auto& v : x.values)
        for (const auto& a : v)
            work.check(a);
}
inline void add(PgTriple& y, const PgTriple& x, const Q& w, Work& work) {
    work.check(w);
    for (unsigned a = 0; a < 3; ++a) {
        y[a] += w * x[a];
        work.check(y[a]);
    }
}
inline PgTriple product(const PgGlobalData& d, std::size_t row, std::span<const PgTriple> x,
                        Work& work) {
    PgTriple y{};
    work.charge();
    for (const auto& term : d.entries(row))
        add(y, x[term.column], term.weight, work);
    return y;
}
inline PgTraceId digest(Identity& id) {
    PgTraceId out{};
    const auto h = id.hash.result();
    std::copy(h.begin(), h.end(), out.begin());
    return out;
}
} // namespace uvlas::structure::chart_detail
