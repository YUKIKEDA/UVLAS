#include "io/flutter_scan_chunk.hpp"

#include "io/critical_chunk_detail.hpp"
#include "structure/pg_history_detail.hpp"

#include <map>
#include <string>
#include <utility>

namespace uvlas::io {
namespace {
using namespace structure::shell::history_detail;
using U = std::uint64_t;
using Chain = std::vector<GrowthPoint>;
std::string label(const Chain& chain) {
    return "flutter_scan_v1_" + std::to_string(chain.front().trial.attempt);
}
// Traverse the immutable track once. A new seed on an existing branch
// starts a disjoint interval, even if the speeds would allow a match.
std::vector<Chain> collect(const FlutterTrack& track, FlutterQueueLimits limits, Work& work) {
    work.charge();
    work.cap.integer_bits = std::min(work.cap.integer_bits, limits.bits);
    const auto count = track.points().size();
    require(count <= limits.trials && count <= work.cap.rows, limit);
    work.reserve<Chain>(count);
    std::vector<Chain> chains;
    chains.reserve(count);
    std::map<U, std::size_t> active;
    auto rows = std::min(limits.rows, work.cap.nonzeros);
    for (const auto& p : track.points()) {
        work.charge();
        const auto& trial = p.trial;
        if (!trial.parent) {
            if (!active.contains(trial.branch))
                work.reserve<decltype(active)::value_type>(1);
            active[trial.branch] = chains.size();
            chains.emplace_back();
        }
        const auto it = active.find(trial.branch);
        require(it != active.end(), Code::StaleGeneration);
        auto& chain = chains.at(it->second);
        const auto n = p.roots.size();
        require(n && p.modes.size() == n && p.angles.size() == p.from_parent.size(),
                Code::InvalidInput);
        require(n <= rows, limit);
        rows -= n;
        work.check(trial.step);
        work.check(trial.speed);
        if (trial.from)
            work.check(*trial.from);
        storage<GrowthPoint>(work, 1, 3);
        storage<GrowthObservation>(work, n, 4);
        storage<GrowthLink>(work, p.from_parent.size());
        GrowthPoint point{trial, {}, {}};
        point.roots.reserve(n);
        for (const auto& root : p.roots) {
            work.charge();
            if (const auto& rates = root.rates.principal) {
                work.check(rates->growth.lower);
                work.check(rates->growth.upper);
                work.check(rates->angular_frequency.lower);
                work.check(rates->angular_frequency.upper);
            }
            point.roots.push_back({root.rates, {}, false});
        }
        point.from_parent.reserve(p.from_parent.size());
        for (std::size_t i = 0; i < p.from_parent.size(); ++i) {
            const auto& group = p.from_parent[i];
            work.reserve<std::size_t>(group.reference.size());
            work.reserve<std::size_t>(group.observed.size());
            point.from_parent.push_back({group, p.angles[i], false});
        }
        chain.push_back(std::move(point));
    }
    return chains;
}
template <class F>
auto run(const F& f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (Code c) {
        return std::unexpected(Failure(c, "flutter.scan_chunk"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit, "flutter.scan_chunk"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(limit, "flutter.scan_chunk"));
    } catch (...) {
        return std::unexpected(Failure(corrupt, "flutter.scan_chunk"));
    }
}
} // namespace
numeric::Result<std::vector<CheckpointChunk>>
flutter_scan_chunks(const FlutterTrack& track, FlutterQueueLimits limits,
                    structure::PgTraceLimits cap, U chunk_bytes,
                    const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        const auto chains = collect(track, limits, work);
        work.reserve<CheckpointChunk>(chains.size());
        std::vector<CheckpointChunk> blocks;
        blocks.reserve(chains.size());
        for (const auto& chain : chains)
            blocks.push_back(
                critical_detail::encode(label(chain), chain, limits, work, chunk_bytes, nullptr));
        return blocks;
    });
}
numeric::Result<std::vector<CriticalScan>>
restore_flutter_scan_chunks(std::span<const CheckpointChunk> blocks, const FlutterTrack& track,
                            FlutterQueueLimits limits, structure::PgTraceLimits cap, U chunk_bytes,
                            const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        const auto chains = collect(track, limits, work);
        require(blocks.size() == chains.size());
        std::map<std::string_view, const CheckpointChunk*> index;
        work.reserve<decltype(index)::value_type>(blocks.size());
        for (const auto& block : blocks) {
            work.charge();
            require(block.name.size() <= 64 && index.emplace(block.name, &block).second);
        }
        // decode charges the result row and each retained sign.
        require(chains.size() <= (cap.bytes - work.bytes) / sizeof(CriticalScan), limit);
        std::vector<CriticalScan> result;
        result.reserve(chains.size());
        for (const auto& chain : chains) {
            const auto key = label(chain);
            const auto it = index.find(key);
            require(it != index.end());
            result.push_back(
                critical_detail::decode(key, *it->second, chain, limits, work, chunk_bytes));
        }
        return result;
    });
}
} // namespace uvlas::io
