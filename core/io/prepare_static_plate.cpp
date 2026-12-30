#include "io/prepare_static_plate.hpp"

#include "numeric/owned_array.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::io {
namespace {
using namespace structure;
using numeric::Code;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
struct Work {
    std::uint64_t bytes, actions;
    const std::stop_token& stop;
    void step() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (!actions)
            throw Code::ResourceExceeded;
        --actions;
    }
    template <class T>
    void reserve(numeric::Array<T>& v, std::size_t n) {
        step();
        if (n > v.max_size() || n > bytes / sizeof(T))
            throw Code::ResourceExceeded;
        bytes -= n * sizeof(T);
        v.reserve(n);
    }
};
numeric::Array<PgTraceSegment> root(const PgPartitionData& data, std::uint64_t boundary,
                                    Work& work) {
    numeric::Array<PgTraceSegment> chain;
    // Select the declared boundary by provenance. The atomic edge ordering
    // and the Case polyline direction are independent of increasing t.
    auto scan = [&](bool emit) {
        std::size_t count = 0;
        for (std::size_t i = 0; i < data.edges.size(); ++i) {
            work.step();
            const auto& e = data.edges[i];
            for (const auto& tag : e.named) {
                work.step();
                if (tag.index != boundary)
                    continue;
                const auto& a = data.vertices[e.first];
                const auto& b = data.vertices[e.second];
                if (!e.domain || a.s != 0 || b.s != 0 || a.t == b.t)
                    throw Code::GeometryInvalid;
                if (emit) {
                    if (a.t < b.t)
                        chain.push_back({i, a.t, b.t, 0, 1});
                    else
                        chain.push_back({i, b.t, a.t, 1, 0});
                }
                ++count;
            }
        }
        return count;
    };
    work.reserve(chain, scan(false));
    scan(true);
    std::sort(chain.begin(), chain.end(), [&](const auto& a, const auto& b) {
        work.step();
        return a.begin < b.begin;
    });
    Rational end = 0;
    for (auto& segment : chain) {
        work.step();
        if (segment.begin != end)
            throw Code::GeometryInvalid;
        end = segment.end;
    }
    if (end != 1)
        throw Code::GeometryInvalid;
    return chain;
}
PgValues seed(const PgSparseChart& chart, const PgValues& reference, PgTraceLimits cap,
              Work& work) {
    const auto& data = chart.data();
    PgValues r;
    work.reserve(r, data.free_columns.size());
    for (auto column : data.free_columns) {
        work.step();
        r.push_back(reference.at(column));
    }
    auto position = take(chart.position({data.id, r}, cap, work.stop));
    if (position.size() != reference.size())
        throw Code::ChartSingular;
    for (std::size_t i = 0; i < reference.size(); ++i) {
        work.step();
        if (position[i] != reference[i])
            throw Code::ChartSingular;
    }
    const auto& equations = chart.equations();
    auto residual = take(equations.residual({equations.data().id, position}, cap, work.stop));
    for (const auto& row : residual) {
        work.step();
        if (row != PgTriple{})
            throw Code::ChartSingular;
    }
    return r;
}
} // namespace
PreparedStaticPlate::PreparedStaticPlate(StaticPlate&& input, structure::PgTransform&& transform,
                                         structure::PgPartition&& partition,
                                         structure::PgTrace&& support,
                                         structure::PgSparseChart&& chart,
                                         structure::PgValues&& state) noexcept
    : input_(std::move(input)),
      transform_(std::move(transform)),
      partition_(std::move(partition)),
      support_(std::move(support)),
      chart_(std::move(chart)),
      free_(std::move(state)) {}
numeric::Result<PreparedStaticPlate> prepare_static_plate(StaticPlate&& input,
                                                          const PlatePreparationLimits& p,
                                                          const std::stop_token& stop) noexcept
    try {
    Work work{p.adapter_bytes, p.adapter_actions, stop};
    work.step();
    const auto& d = input.data();
    if (d.quantities.empty() || d.mesh.thickness.empty())
        throw Code::StaleGeneration;
    auto rank = [&] {
        auto dictionary = take(PgDictionary::make(d.graph, p.dictionary, stop));
        return take(PgRank::make(dictionary, d.domain, p.rank, stop));
    }();
    auto partition = take(PgPartition::make(rank, d.mesh, p.partition, stop));
    auto transform = [&] {
        auto gram =
            take(PgPlate::integrate(std::move(rank), {d.frame.length, d.mesh.thickness.front()},
                                    p.gram_bits, p.integration, stop));
        return take(
            std::move(gram).condition(p.factor_bits, p.transform_bits, p.conditioning, stop));
    }();
    auto chain = root(partition.data(), d.root_boundary, work);
    auto support = take(
        PgTrace::make({transform, partition, d.frame, chain, {}}, nullptr, nullptr, p.trace, stop));
    auto equations = take(PgGlobalConstraints::prepare(
        std::array{PgGlobalPatch{d.shell, transform, partition, d.frame}},
        std::array{PgConstraintSource{d.support, support, 0, {}}}, p.chart, stop));
    auto chart = take(PgSparseChart::prepare(std::move(equations), p.chart, stop));
    auto state = seed(chart, support.data().reference.values, p.trace, work);
    work.step();
    return PreparedStaticPlate(std::move(input), std::move(transform), std::move(partition),
                               std::move(support), std::move(chart), std::move(state));
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "plate.prepare"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "plate.prepare"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "plate.prepare"});
}
} // namespace uvlas::io
