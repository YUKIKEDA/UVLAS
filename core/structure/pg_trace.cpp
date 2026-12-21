#include "structure/pg_trace_detail.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <utility>
namespace uvlas::structure {
namespace {
using namespace trace_detail;
struct Identity {
    Work& work;
    boost::hash2::sha2_256 hash;
    void word(Size x) {
        work.charge();
        std::array<unsigned char, 8> bytes{};
        for (unsigned i = 0; i < 8; ++i)
            bytes[7 - i] = static_cast<unsigned char>(x >> (8 * i));
        hash.update(bytes.data(), bytes.size());
    }
    template <class Integer>
    void integer(const Integer& x) {
        const auto& storage = x.backend();
        word(x < 0 ? 1 : 0);
        if (x == 0) {
            word(0);
            return;
        }
        const auto size = boost::multiprecision::msb(abs(x)) / 8 + 1;
        word(size);
        work.charge(size);
        constexpr unsigned width = sizeof(boost::multiprecision::limb_type);
        for (auto i = size; i > 0; --i) {
            const auto j = i - 1;
            const auto octet =
                static_cast<unsigned char>(storage.limbs()[j / width] >> (8 * (j % width)));
            hash.update(&octet, 1);
        }
    }
    void rational(const Q& x) {
        work.check(x);
        integer(numerator(x));
        integer(denominator(x));
    }
};
PgTraceId identity(const PgTraceSide& side, Work& work) {
    const auto& d = side.partition.data();
    const auto& transform = side.transform;
    const auto& b = transform.basis();
    if (b.basis.empty() || d.volumes.empty() || transform.units().empty())
        throw Code::InvalidInput;
    work.charge(d.domain.size());
    if (d.graph.n != b.graph.n || d.graph.x0 != b.graph.x0 || d.graph.width != b.graph.width ||
        d.graph.sweep != b.graph.sweep || d.graph.height != b.graph.height ||
        d.domain != b.domain || d.cells.size() != b.area.size())
        throw Code::StaleGeneration;
    for (std::size_t i = 0; i < b.area.size(); ++i) {
        work.charge();
        if (b.area[i] != d.cells[i].area)
            throw Code::StaleGeneration;
    }
    Identity id{work, {}};
    id.word(1);
    id.hash.update(d.identity.data(), d.identity.size());
    for (const auto& row : side.frame.rotation)
        for (const auto& value : row)
            id.rational(value);
    for (const auto& x : side.frame.origin)
        id.rational(x);
    id.rational(side.frame.length);
    id.word(b.selected.size());
    for (const auto x : b.selected)
        id.word(x);
    id.word(transform.bits());
    for (const auto& x : transform.units())
        id.integer(x);
    PgTraceId output{};
    const auto hash = id.hash.result();
    std::copy(hash.begin(), hash.end(), output.begin());
    return output;
}
void positions(PgTraceData& out, const PgTraceSide& side, Work& work) {
    const auto n = side.transform.basis().selected.size();
    const auto offset = out.translation.size();
    work.reserve<PgTriple>(n);
    work.reserve<Q>(n);
    out.translation.resize(offset + n);
    auto& q = out.reference.values;
    q.resize(offset + n);
    const auto& frame = side.frame;
    for (const unsigned k : {30U, 0U, 1U, 2U, 27U, 28U, 29U}) {
        work.charge(n * n);
        const auto col = side.transform.required(k);
        if (!col)
            throw col.error();
        for (const auto& [i, v] : *col) {
            work.check(v);
            if (k == 30)
                out.translation[offset + i] = v;
            for (unsigned c = 0; c < 3; ++c) {
                auto& x = q[offset + i][c];
                if (k == 30)
                    x += v * frame.origin[c];
                else
                    x += v * frame.length * frame.rotation[c][k % 3];
                work.check(x);
            }
        }
    }
}
void validate_state(const PgTraceData& d, const PgTraceState& x, Work& work) {
    if (x.left != d.reference.left || x.right != d.reference.right)
        throw Code::StaleGeneration;
    if (x.values.size() != d.reference.values.size())
        throw Code::InvalidInput;
    for (const auto& triple : x.values)
        for (const auto& v : triple)
            work.check(v);
}
void validate_limits(const PgTraceData& d, Work& work) {
    work.charge();
    if (d.original.empty())
        throw Code::InvalidInput;
    if (d.original.size() > work.cap.rows || d.nonzeros > work.cap.nonzeros)
        throw Code::ResourceExceeded;
}
PgTriple project(const PgTraceData& d, const PgTraceRow& row, const PgTraceState& x, Work& work) {
    PgTriple result{};
    for (const auto& term : d.normalized[row.normalized].terms) {
        work.charge();
        for (unsigned c = 0; c < 3; ++c)
            result[c] += term.weight * x.values[term.column][c];
    }
    for (auto& v : result) {
        v *= row.scale;
        work.check(v);
    }
    return result;
}
} // namespace
numeric::Result<PgTrace> PgTrace::make(const PgTraceSide& left, const PgTraceSide* right,
                                       const PgTraceState* prescribed, PgTraceLimits limits,
                                       const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits, stop};
        work.reserve<PgTraceData>(1);
        if (right && prescribed)
            throw Code::InvalidInput;
        PgTrace trace;
        auto& d = trace.data_;
        d.reference.left = identity(left, work);
        d.left_columns = static_cast<unsigned>(left.transform.basis().selected.size());
        positions(d, left, work);
        if (right) {
            d.reference.right = identity(*right, work);
            positions(d, *right, work);
        }
        if (prescribed)
            validate_state(d, *prescribed, work);
        assemble(d, left, right, work);
        for (auto& row : d.original) {
            auto value = project(d, row, prescribed ? *prescribed : d.reference, work);
            if (right && value != PgTriple{})
                throw Code::GeometryInvalid;
            row.rhs = std::move(value);
        }
        work.charge(0);
        d.actions = work.actions;
        d.bytes = work.bytes;
        return trace;
    });
}
numeric::Result<PgTraceAction> PgTrace::apply(const PgTraceState& x, PgTraceLimits limits,
                                              const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        validate_limits(data_, work);
        validate_state(data_, x, work);
        work.reserve<PgTriple>(data_.original.size());
        work.reserve<PgTriple>(data_.original.size());
        PgTraceAction result;
        result.product.reserve(data_.original.size());
        result.residual.reserve(data_.original.size());
        for (const auto& row : data_.original) {
            const auto p = project(data_, row, x, work);
            result.product.push_back(p);
            auto& residual = result.residual.emplace_back();
            for (unsigned c = 0; c < 3; ++c) {
                residual[c] = p[c] - row.rhs[c];
                work.check(residual[c]);
            }
        }
        work.charge(0);
        return result;
    });
}
numeric::Result<PgTraceState> PgTrace::transpose(std::span<const PgTriple> lambda,
                                                 PgTraceLimits limits,
                                                 const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        validate_limits(data_, work);
        if (lambda.size() != data_.original.size())
            throw Code::InvalidInput;
        work.reserve<PgTriple>(data_.reference.values.size());
        PgTraceState out{data_.reference.left, data_.reference.right, {}};
        out.values.resize(data_.reference.values.size());
        for (std::size_t i = 0; i < lambda.size(); ++i) {
            const auto& row = data_.original[i];
            for (const auto& v : lambda[i])
                work.check(v);
            for (const auto& w : data_.normalized[row.normalized].terms) {
                const Q factor = row.scale * w.weight;
                for (unsigned c = 0; c < 3; ++c) {
                    auto& v = out.values[w.column][c];
                    v += factor * lambda[i][c];
                    work.check(v);
                }
            }
        }
        work.charge(0);
        return out;
    });
}
numeric::Result<std::vector<PgTriple>>
PgTrace::restore(std::span<const PgTriple> dual, PgTraceLimits limits,
                 const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        validate_limits(data_, work);
        if (dual.size() != data_.normalized.size())
            throw Code::InvalidInput;
        work.reserve<PgTriple>(data_.original.size());
        std::vector<PgTriple> result(data_.original.size());
        for (std::size_t i = 0; i < dual.size(); ++i) {
            const auto j = data_.normalized[i].first;
            for (unsigned c = 0; c < 3; ++c) {
                work.check(dual[i][c]);
                result[j][c] = dual[i][c] / data_.original[j].scale;
                work.check(result[j][c]);
            }
        }
        work.charge(0);
        return result;
    });
}
} // namespace uvlas::structure
