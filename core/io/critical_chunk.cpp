#include "io/critical_chunk.hpp"

#include "io/critical_chunk_detail.hpp"
#include "structure/pg_history_detail.hpp"

#include <algorithm>
#include <array>
#include <string_view>
namespace uvlas::io {
namespace {
using namespace structure::shell::history_detail;
using U = std::uint64_t;
constexpr std::string_view name = "flutter_critical_v1";
constexpr U version = 1;
constexpr std::array kinds{numeric::RootKind::Zero, numeric::RootKind::PositiveReal,
                           numeric::RootKind::NegativeReal, numeric::RootKind::Oscillatory};
constexpr std::array signs{numeric::GrowthSign::Decaying, numeric::GrowthSign::Unresolved,
                           numeric::GrowthSign::Growing};
constexpr std::array angles{numeric::AngleDecision::Within, numeric::AngleDecision::Exceeds,
                            numeric::AngleDecision::Unresolved,
                            numeric::AngleDecision::RankDeficient};
template <typename T, std::size_t N>
U index_of(const std::array<T, N>& order, T entry) {
    const auto it = std::ranges::find(order, entry);
    require(it != order.end(), Code::InvalidInput);
    return static_cast<U>(it - order.begin());
}
struct Save {
    Writer writer;
    void word(U value) {
        writer.word(value);
    }
    void scalar(const Q& value) {
        writer.scalar(value);
    }
};
struct Restore {
    Reader reader;
    void word(U value) {
        require(reader.word() == value);
    }
    void scalar(const Q& value) {
        require(reader.scalar() == value);
    }
};
// Read only as many records as the verified inputs require. No sizes or
// indices in the chunk control allocation, iteration or vector access.
template <class Codec>
void fields(Codec& out, std::span<const GrowthPoint> points, const CriticalScan& scan) {
    auto optional = [&](const std::optional<Q>& value) {
        out.word(value.has_value());
        if (value)
            out.scalar(*value);
    };
    auto range = [&](const numeric::RateInterval& x) {
        out.scalar(x.lower);
        out.scalar(x.upper);
    };
    out.word(points.size());
    for (std::size_t i = 0; i < points.size(); ++i) {
        const auto& p = points[i];
        // Source file digests are not compatibility fingerprints. The
        // current verified trial supplies both digests after restart.
        out.scalar(p.trial.step);
        out.word(p.trial.branch);
        out.word(p.trial.attempt);
        out.word(p.trial.parent);
        optional(p.trial.from);
        out.scalar(p.trial.speed);
        out.word(p.roots.size());
        for (std::size_t j = 0; j < p.roots.size(); ++j) {
            const auto& root = p.roots[j];
            const auto& rates = root.rates;
            out.word(index_of(kinds, rates.kind));
            out.word(rates.at_static_boundary);
            out.word(rates.principal.has_value());
            if (rates.principal) {
                range(rates.principal->growth);
                range(rates.principal->angular_frequency);
            }
            optional(root.uncertainty);
            out.word(root.eligible);
            out.word(index_of(signs, scan.signs[i][j]));
        }
        out.word(p.from_parent.size());
        for (const auto& link : p.from_parent) {
            out.word(link.group.reference.size());
            for (auto j : link.group.reference)
                out.word(j);
            for (auto j : link.group.observed)
                out.word(j);
            out.word(index_of(angles, link.angle));
            out.word(link.confirmed);
        }
    }
    out.word(scan.interrupted);
    out.word(scan.intervals.size());
    for (const auto& interval : scan.intervals) {
        for (const auto* end : {&interval.lower, &interval.upper}) {
            out.word(end->attempt);
            out.word(end->root);
            out.scalar(end->speed);
            range(end->growth);
        }
    }
}
CriticalScan replay(std::span<const GrowthPoint> points, FlutterQueueLimits limits, Work& work) {
    require(points.size() <= limits.trials && points.size() <= work.cap.rows, limit);
    U count = 0;
    for (const auto& p : points) {
        work.charge();
        require(p.roots.size() <= limits.rows - count, limit);
        count += p.roots.size();
        work.check(p.trial.speed);
        work.check(p.trial.step);
        if (p.trial.from)
            work.check(*p.trial.from);
        for (const auto& root : p.roots) {
            work.charge();
            const auto& rates = root.rates;
            if (root.uncertainty)
                work.check(*root.uncertainty);
            require(
                static_cast<U>(rates.kind) <= static_cast<U>(numeric::RootKind::Oscillatory) &&
                    rates.principal.has_value() == (rates.kind != numeric::RootKind::Zero) &&
                    (!rates.at_static_boundary || rates.kind == numeric::RootKind::PositiveReal),
                Code::InvalidInput);
            if (rates.principal) {
                const auto& x = *rates.principal;
                work.check(x.growth.lower);
                work.check(x.growth.upper);
                work.check(x.angular_frequency.lower);
                work.check(x.angular_frequency.upper);
                require(x.growth.lower <= x.growth.upper &&
                            x.angular_frequency.lower <= x.angular_frequency.upper,
                        Code::InvalidInput);
            }
        }
        require(p.from_parent.size() <= p.roots.size(), Code::InvalidInput);
        for (const auto& link : p.from_parent) {
            work.charge();
            require(static_cast<U>(link.angle) <=
                        static_cast<U>(numeric::AngleDecision::RankDeficient),
                    Code::InvalidInput);
        }
    }
    require(count <= work.cap.nonzeros, limit);
    // One seed, one sign row per point, at most one open endpoint and
    // one new interval per observation. Allow for vector growth.
    storage<CriticalScan>(work, 1, 2);
    work.reserve<std::vector<numeric::GrowthSign>>(points.size());
    work.reserve<numeric::GrowthSign>(count);
    work.reserve<char>(count);
    work.reserve<char>(count);
    storage<std::optional<GrowthEndpoint>>(work, count, 3);
    storage<CriticalInterval>(work, count, 6);
    storage<CriticalInterval>(work, count, 6);
    auto result = critical_intervals(points, limits, work.stop);
    if (!result)
        throw result.error();
    return std::move(*result);
}
template <class F>
auto run(const F& f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (Code c) {
        return std::unexpected(Failure(c, "flutter.critical_chunk"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(limit, "flutter.critical_chunk"));
    } catch (const std::length_error&) {
        return std::unexpected(Failure(limit, "flutter.critical_chunk"));
    } catch (...) {
        return std::unexpected(Failure(corrupt, "flutter.critical_chunk"));
    }
}
} // namespace

CheckpointChunk critical_detail::encode(std::string_view label, std::span<const GrowthPoint> points,
                                        FlutterQueueLimits limits, Work& work, U chunk_bytes,
                                        const CriticalScan* expected) {
    const auto scan = replay(points, limits, work);
    if (expected)
        require(scan == *expected, Code::InvalidInput);
    work.reserve<char>(label.size() + 1);
    work.reserve<std::int64_t>(1);
    const U budget = std::min(chunk_bytes, work.cap.bytes - work.bytes);
    Save size{{work, budget, nullptr}};
    size.word(version);
    fields(size, points, scan);
    const U used = budget - size.writer.remaining;
    const U padding = (8 - used % 8) % 8;
    require(padding <= size.writer.remaining, limit);
    const U n = used + padding;
    work.reserve<unsigned char>(n);
    CheckpointChunk block{
        std::string(label), ChunkType::U64, {static_cast<std::int64_t>(n / 8)}, {}, {}};
    block.bytes.reserve(n);
    Save output{{work, used, &block.bytes}};
    output.word(version);
    fields(output, points, scan);
    require(!output.writer.remaining);
    block.bytes.resize(n, 0);
    block.sha256 = checksum(block.bytes, work);
    return block;
}
CriticalScan critical_detail::decode(std::string_view label, const CheckpointChunk& chunk,
                                     std::span<const GrowthPoint> checked,
                                     FlutterQueueLimits limits, Work& work, U chunk_bytes) {
    require(chunk.bytes.size() <= chunk_bytes, limit);
    work.reserve<unsigned char>(chunk.bytes.size());
    require(chunk.name == label && chunk.dtype == ChunkType::U64 && chunk.shape.size() == 1 &&
            chunk.bytes.size() % 8 == 0 &&
            chunk.shape[0] == static_cast<std::int64_t>(chunk.bytes.size() / 8));
    require(checksum(chunk.bytes, work) == chunk.sha256);
    Restore input{{work, chunk.bytes}};
    require(input.reader.word() == version, incompatible);
    auto result = replay(checked, limits, work);
    fields(input, checked, result);
    const auto tail = input.reader.bytes;
    require(tail.size() < 8 && std::ranges::all_of(tail, [](auto byte) { return byte == 0; }));
    return result;
}
numeric::Result<CheckpointChunk> critical_chunk(std::span<const GrowthPoint> points,
                                                const CriticalScan& scan, FlutterQueueLimits limits,
                                                structure::PgTraceLimits cap, U chunk_bytes,
                                                const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        return critical_detail::encode(name, points, limits, work, chunk_bytes, &scan);
    });
}
numeric::Result<CriticalScan> restore_critical_chunk(const CheckpointChunk& chunk,
                                                     std::span<const GrowthPoint> checked,
                                                     FlutterQueueLimits limits,
                                                     structure::PgTraceLimits cap, U chunk_bytes,
                                                     const std::stop_token& stop) noexcept {
    return run([&] {
        Work work{cap, stop};
        return critical_detail::decode(name, chunk, checked, limits, work, chunk_bytes);
    });
}
} // namespace uvlas::io
