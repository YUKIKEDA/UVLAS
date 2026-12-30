#include "io/flutter_queue_chunk.hpp"

#include "structure/pg_history_detail.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::io {
namespace {
using namespace structure::shell::history_detail;
using U = std::uint64_t;
constexpr std::string_view name = "flutter_queue_v1";
constexpr std::array reports{
    FlutterReport::Seed,       FlutterReport::Corrected,       FlutterReport::Reduce,
    FlutterReport::LimitPoint, FlutterReport::AmbiguousBranch, FlutterReport::Rejected};
constexpr std::array states{
    FlutterState::Pending,    FlutterState::ReachedUpper,    FlutterState::NoIncrement,
    FlutterState::PointLimit, FlutterState::RetryLimit,      FlutterState::NeedsArclength,
    FlutterState::LimitPoint, FlutterState::AmbiguousBranch, FlutterState::Rejected};
template <class T, std::size_t N>
U ordinal(const std::array<T, N>& values, T value) {
    const auto pos = std::ranges::find(values, value);
    require(pos != values.end(), Code::InvalidInput);
    return static_cast<U>(pos - values.begin());
}
void write_trial(Writer& out, const FlutterTrial& trial) {
    out.word(trial.branch);
    out.word(trial.attempt);
    out.word(trial.parent);
    out.word(trial.from.has_value());
    if (trial.from)
        out.scalar(*trial.from);
    out.scalar(trial.speed);
}
void write(Writer& out, const FlutterQueue& q, const std::optional<FlutterTrial>& next) {
    out.word(1);
    require(!q.journal().empty() || next, Code::InvalidInput);
    out.scalar(next ? next->step : q.journal().front().trial.step);
    out.word(q.journal().size());
    for (const auto& item : q.journal()) {
        out.word(ordinal(reports, item.report));
        write_trial(out, item.trial);
    }
    out.word(q.ranges().size());
    for (const auto& r : q.ranges()) {
        out.word(r.branch);
        out.scalar(r.interval.lower);
        out.scalar(r.interval.upper);
        out.word(r.parent);
        out.word(r.accepted.has_value());
        if (r.accepted)
            out.scalar(*r.accepted);
        out.word(ordinal(states, r.state));
    }
    out.word(next.has_value());
    if (next)
        write_trial(out, *next);
}
bool flag(Reader& in) {
    const auto value = in.word();
    require(value <= 1);
    return value != 0;
}
FlutterTrial read_trial(Reader& in, const FlutterSearch& search) {
    // Source bytes are provenance. A checked restart Case can have a new path
    // and a restart declaration. Bind live trial IDs to the current inputs.
    FlutterTrial t{search.source.digest,
                   search.requirements.digest,
                   search.step,
                   in.word(),
                   in.word(),
                   in.word(),
                   {},
                   {}};
    if (flag(in))
        t.from = in.scalar();
    t.speed = in.scalar();
    return t;
}
template <class F>
auto checked(const F& run) noexcept -> decltype(run()) {
    try {
        return run();
    } catch (Code c) {
        return std::unexpected(numeric::Failure(c, "flutter.queue_chunk"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(limit, "flutter.queue_chunk"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(limit, "flutter.queue_chunk"));
    } catch (...) {
        return std::unexpected(numeric::Failure(corrupt, "flutter.queue_chunk"));
    }
}
} // namespace
numeric::Result<CheckpointChunk> flutter_queue_chunk(const FlutterQueue& q,
                                                     structure::PgTraceLimits cap, U bytes,
                                                     const std::stop_token& stop) noexcept {
    return checked([&]() -> numeric::Result<CheckpointChunk> {
        Work work{cap, stop};
        work.charge();
        require(q.journal().size() <= cap.rows && q.ranges().size() <= cap.rows, limit);
        auto next = q.next(stop);
        if (!next)
            return std::unexpected(next.error());
        Writer count{work, bytes, nullptr};
        write(count, q, *next);
        const U used = bytes - count.remaining;
        const U padding = (8 - used % 8) % 8;
        require(padding <= count.remaining, limit);
        work.reserve<unsigned char>(used + padding);
        CheckpointChunk chunk{std::string(name),
                              ChunkType::U64,
                              {static_cast<std::int64_t>((used + padding) / 8)},
                              {},
                              {}};
        chunk.bytes.reserve(used + padding);
        Writer out{work, used, &chunk.bytes};
        write(out, q, *next);
        require(!out.remaining);
        chunk.bytes.resize(used + padding, 0);
        chunk.sha256 = checksum(chunk.bytes, work);
        return chunk;
    });
}
numeric::Result<FlutterQueue>
resume_flutter_queue(const FlutterSearch& search, FlutterQueueLimits limits,
                     std::span<const FlutterTrial> spectra, const CheckpointChunk& chunk,
                     structure::PgTraceLimits cap, U bytes, const std::stop_token& stop) noexcept {
    return checked([&]() -> numeric::Result<FlutterQueue> {
        cap.integer_bits = std::min(cap.integer_bits, limits.bits);
        Work work{cap, stop};
        work.charge();
        require(chunk.name == name && chunk.dtype == ChunkType::U64, incompatible);
        require(chunk.bytes.size() <= bytes, limit);
        require(chunk.bytes.size() % 8 == 0 && chunk.shape.size() == 1 &&
                chunk.shape.front() == static_cast<std::int64_t>(chunk.bytes.size() / 8));
        require(checksum(chunk.bytes, work) == chunk.sha256);
        Reader in{work, chunk.bytes};
        require(in.word() == 1, incompatible);
        require(in.scalar() == search.step, incompatible);
        const auto n = in.word();
        require(n <= limits.trials && n <= cap.rows, limit);
        require(n <= in.bytes.size() / 40);
        storage<FlutterAttempt>(work, n, 3);
        std::vector<FlutterAttempt> journal;
        journal.reserve(n);
        for (U i = 0; i < n; ++i) {
            const auto value = in.word();
            require(value < reports.size());
            journal.push_back({read_trial(in, search), reports[value]});
        }
        const auto m = in.word();
        require(m <= limits.rows && m <= cap.rows, limit);
        require(m <= in.bytes.size() / 32);
        storage<FlutterRange>(work, m, 3);
        std::vector<FlutterRange> ranges;
        ranges.reserve(m);
        for (U i = 0; i < m; ++i) {
            FlutterRange r{in.word(), {in.scalar(), in.scalar()}, in.word(), {}};
            if (flag(in))
                r.accepted = in.scalar();
            const auto value = in.word();
            require(value < states.size());
            r.state = states[value];
            ranges.push_back(std::move(r));
        }
        std::optional<FlutterTrial> next;
        if (flag(in))
            next = read_trial(in, search);
        require(in.bytes.size() < 8 &&
                std::ranges::all_of(in.bytes, [](auto x) { return x == 0; }));
        return FlutterQueue::restore(search, limits, journal, ranges, spectra, next, stop);
    });
}
} // namespace uvlas::io
