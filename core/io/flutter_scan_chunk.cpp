#include "io/flutter_scan_chunk.hpp"

#include "io/critical_chunk_detail.hpp"
#include "io/flutter_growth_detail.hpp"
#include "structure/pg_history_detail.hpp"

#include <array>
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
std::vector<CriticalScan> decode(std::span<const CheckpointChunk> blocks,
                                 std::span<const Chain> chains, FlutterQueueLimits limits,
                                 Work& work, U chunk_bytes) {
    require(blocks.size() == chains.size());
    std::map<std::string_view, const CheckpointChunk*> index;
    work.reserve<decltype(index)::value_type>(blocks.size());
    for (const auto& block : blocks) {
        work.charge();
        require(block.name.size() <= 64 && index.emplace(block.name, &block).second);
    }
    // decode charges the result row and each retained sign.
    require(chains.size() <= (work.cap.bytes - work.bytes) / sizeof(CriticalScan), limit);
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
}
struct Prefix {
    std::span<const CheckpointChunk> blocks;
    U accepted, chunk_bytes;
};
// Traverse the immutable track once. A new seed on an existing branch
// starts a disjoint interval, even if the speeds would allow a match.
std::vector<Chain> collect(const FlutterTrack& track, FlutterQueueLimits limits, Work& work,
                           const FlutterScanEvidence& evidence, const Prefix* prefix = nullptr) {
    work.charge();
    work.cap.integer_bits = std::min(work.cap.integer_bits, limits.bits);
    const auto count = track.points().size();
    require(count <= limits.trials && count <= work.cap.rows, limit);
    if (prefix)
        require(prefix->accepted && prefix->accepted <= count);
    U visited = 0;
    work.reserve<Chain>(count);
    std::vector<Chain> chains;
    chains.reserve(count);
    struct Cursor {
        std::size_t chain;
        const TrackedSpectrum* parent;
    };
    std::map<U, Cursor> active;
    auto rows = std::min(limits.rows, work.cap.nonzeros);
    for (const auto& p : track.points()) {
        work.charge();
        const auto& trial = p.trial;
        if (!trial.parent) {
            if (!active.contains(trial.branch))
                work.reserve<decltype(active)::value_type>(1);
            active[trial.branch] = {chains.size(), nullptr};
            chains.emplace_back();
        }
        const auto it = active.find(trial.branch);
        require(it != active.end(), Code::StaleGeneration);
        auto& cursor = it->second;
        require(p.roots.size() <= rows, limit);
        rows -= p.roots.size();
        storage<GrowthPoint>(work, 1, 3);
        chains.at(cursor.chain)
            .push_back(growth_detail::observe(p, cursor.parent, evidence.qualify, evidence.confirm,
                                              evidence.confirm_group, work));
        cursor.parent = &p;
        if (prefix && ++visited == prefix->accepted)
            (void)decode(prefix->blocks, chains, limits, work, prefix->chunk_bytes);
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
                    structure::PgTraceLimits cap, U chunk_bytes, const std::stop_token& stop,
                    const FlutterScanEvidence& evidence) noexcept {
    return run([&] {
        Work work{cap, stop};
        const auto chains = collect(track, limits, work, evidence);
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
                            const std::stop_token& stop,
                            const FlutterScanEvidence& evidence) noexcept {
    return run([&] {
        Work work{cap, stop};
        const auto chains = collect(track, limits, work, evidence);
        return decode(blocks, chains, limits, work, chunk_bytes);
    });
}
numeric::Result<std::vector<GroupCriticalScan>> resume_flutter_group_scans(
    std::span<const CheckpointChunk> blocks, U accepted, const FlutterTrack& track,
    FlutterQueueLimits limits, structure::PgTraceLimits cap, U chunk_bytes,
    const FlutterScanEvidence& evidence, const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        const Prefix prefix{blocks, accepted, chunk_bytes};
        const auto chains = collect(track, limits, work, evidence, &prefix);
        storage<GroupCriticalScan>(work, chains.size(), 3);
        std::vector<GroupCriticalScan> result;
        result.reserve(chains.size());
        for (const auto& chain : chains) {
            // Every observation has at most one incoming and one outgoing
            // membership. Each group interval needs at least two incoming
            // members, allowing for growth of the result vector.
            for (const auto& point : chain) {
                const auto n = point.roots.size();
                storage<std::optional<numeric::RateInterval>>(work, n, 2);
                storage<std::array<std::optional<std::size_t>, 2>>(work, n);
                storage<std::array<std::size_t, 2>>(work, n);
                storage<GroupInterval>(work, n, 6);
            }
            auto scan = group_critical_intervals(chain, limits, stop);
            if (!scan)
                throw scan.error();
            result.push_back(std::move(*scan));
        }
        return result;
    });
}
} // namespace uvlas::io
