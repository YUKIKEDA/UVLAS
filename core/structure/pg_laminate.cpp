#include "structure/pg_laminate.hpp"

#include "structure/pg_laminate_orientation.hpp"

#include <new>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace uvlas::structure::shell {
namespace {
using numeric::Code;
using numeric::Failure;
void accumulate(Scalar& target, const Scalar& value) {
    target += value;
    if (!boost::multiprecision::isfinite(target))
        throw Failure(Code::Nonfinite, "pg.laminate.sum");
}
void reserve(std::uint64_t& budget, std::uint64_t count, std::uint64_t width) {
    if (count > budget / width)
        throw Failure(Code::ResourceExceeded, "pg.laminate.capacity");
    budget -= count * width;
}
} // namespace
numeric::Result<Action> integrate_laminate(const PgTransform& transform, const PgFrame& frame,
                                           const PgPartition& partition, const PgQuadrature& rule,
                                           std::span<const Layer> layers, State state,
                                           LaminateLimits limits,
                                           const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "pg.laminate.start");
    const auto& p = partition.data();
    const auto& q = rule.data();
    const auto& b = transform.basis();
    const auto& x = b.graph;
    const auto& y = p.graph;
    if (p.identity != q.identity || x.n != y.n || x.x0 != y.x0 || x.width != y.width ||
        x.sweep != y.sweep || x.height != y.height || b.domain != p.domain)
        throw Failure(Code::StaleGeneration, "pg.laminate.reference");
    const auto n = b.basis.size();
    if (n == 0 || n > 933 || state.position.size() != n || state.direction.size() != n ||
        layers.size() != p.mesh.layers.size() || q.volumes.empty())
        throw Failure(Code::InvalidInput, "pg.laminate.shape");
    // One initial tick, n state checks, one point, a complete layer search,
    // n gradients and n duals in evaluate, then n row accumulations here.
    auto& material = limits.material;
    reserve(material.visits, q.volumes.size(), 2 + 4 * n);
    reserve(material.visits, layers.size(), q.volumes.size());
    reserve(material.bytes, n, 3 * sizeof(Vec));
    reserve(material.bytes, q.volumes.size(), sizeof(Stress));
    Action out{};
    out.force.resize(n);
    out.tangent.resize(n);
    out.mass.resize(n);
    out.stress.reserve(q.volumes.size());
    for (const auto& v : q.volumes) {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "pg.laminate.point");
        if (v.volume >= p.volumes.size())
            throw Failure(Code::StaleGeneration, "pg.laminate.volume");
        const PgSample point{p.volumes[v.volume], v.location};
        const auto sample = pg_samples(transform, frame, std::span(&point, 1), limits.reference,
                                       limits.sample_bytes, stop);
        if (!sample)
            return std::unexpected(sample.error());
        limits.reference.visits -= sample->visits;
        auto local = evaluate(*sample, std::span(&v.mapped_weight, 1), layers, state,
                              {material.bytes, 2 + 3 * n + layers.size()}, stop);
        if (!local)
            return std::unexpected(local.error());
        accumulate(out.energy, local->energy);
        for (std::size_t i = 0; i < n; ++i) {
            if (stop.stop_requested())
                throw Failure(Code::Cancelled, "pg.laminate.accumulate");
            for (unsigned k = 0; k < 3; ++k) {
                accumulate(out.force[i][k], local->force[i][k]);
                accumulate(out.tangent[i][k], local->tangent[i][k]);
                accumulate(out.mass[i][k], local->mass[i][k]);
            }
        }
        out.stress.push_back(std::move(local->stress.front()));
    }
    detail::certify_orientation(transform, frame.length, p, state.position, limits.orientation,
                                stop);
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.laminate.storage"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.laminate.size"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.laminate.arithmetic"));
}

numeric::Result<LaminateGram> LaminateGram::prepare(PgRank&& rank, PgFrame&& frame, PgPartition&& p,
                                                    PgQuadrature&& q, PgGramLimits limits,
                                                    const std::stop_token& stop) noexcept {
    static_assert(std::is_nothrow_move_constructible_v<PgFrame>);
    auto g = PgVolumeGram::integrate(std::move(rank), frame, p, q, limits, stop);
    if (!g)
        return std::unexpected(g.error());
    return LaminateGram(std::move(*g), std::move(frame), std::move(p), std::move(q));
}
numeric::Result<ConditionedLaminate>
LaminateGram::condition(unsigned factor_bits, unsigned transform_bits, PgTransformLimits limits,
                        const std::stop_token& stop) && noexcept {
    auto t = std::move(gram_).condition(factor_bits, transform_bits, limits, stop);
    if (!t)
        return std::unexpected(t.error());
    return ConditionedLaminate(std::move(*t), std::move(frame_), std::move(partition_),
                               std::move(rule_));
}
} // namespace uvlas::structure::shell
