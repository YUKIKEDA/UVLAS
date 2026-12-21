#include "io/stencil_chunks.hpp"

#include "io/environment_chunk.hpp"
#include "structure/pg_history_detail.hpp"

#include <limits>
namespace uvlas::io {
namespace {
using namespace structure::shell::history_detail;
namespace j1 = coupled::j1;
using U = std::uint64_t;
using Text = std::string_view;
using Chunks = std::vector<CheckpointChunk>;
constexpr std::array<Text, 10> names{"stencil_0_policy_forcing", "stencil_1_prior_plate",
                                     "stencil_2_prior_wake",     "stencil_3_prior_tail",
                                     "stencil_4_plate",          "stencil_5_wake",
                                     "stencil_6_output",         "stencil_hi",
                                     "stencil_layout",           "stencil_lo"};
constexpr unsigned hi = 7, layout = 8, lo = 9;
constexpr U version = 1;
template <class T>
T take(numeric::Result<T> v) {
    if (!v)
        throw v.error();
    return std::move(*v);
}
void word(std::vector<unsigned char>& out, U x) {
    for (unsigned i = 0; i < 8; ++i) {
        out.push_back(static_cast<unsigned char>(x & 255U));
        x >>= 8;
    }
}
void charge(EndpointChunkLimits& limits, U n) {
    require(limits.chunks && n <= limits.chunk_bytes && n <= limits.total_bytes, limit);
    --limits.chunks;
    limits.total_bytes -= n;
}
ChunkType type(unsigned i) {
    return i == hi || i == lo ? ChunkType::F64 : ChunkType::U64;
}
Chunks split(Bytes image, const j1::EndpointLayout& plan, Work& work, EndpointChunkLimits& limits) {
    const auto n = plan.pairs.size();
    require(n <= image.size() / 16 && n <= std::numeric_limits<U>::max() / 8 - 8, limit);
    std::array<U, 10> sizes{};
    sizes[hi] = sizes[lo] = 8 * n;
    sizes[layout] = 8 * (8 + n);
    U end = 0;
    std::size_t pair = 0;
    for (unsigned i = 0; i < 7; ++i) {
        const auto length = plan.lengths[i];
        require(length <= image.size() - end);
        const auto start = end;
        end += length;
        U kept = length;
        U cursor = start;
        while (pair < n && plan.pairs[pair] < end) {
            work.charge();
            const auto pos = plan.pairs[pair++];
            require(cursor <= pos && end - pos >= 16);
            cursor = pos + 16;
            kept -= 16;
        }
        require(kept <= std::numeric_limits<U>::max() - 7, limit);
        sizes[i] = (kept + 7) / 8 * 8;
    }
    require(end == image.size() && pair == n);
    Chunks out;
    work.reserve<CheckpointChunk>(names.size());
    out.reserve(names.size());
    for (unsigned i = 0; i < names.size(); ++i) {
        charge(limits, sizes[i]);
        work.reserve<unsigned char>(sizes[i]);
        out.push_back(
            {std::string(names[i]), type(i), {static_cast<std::int64_t>(sizes[i] / 8)}, {}, {}});
        out.back().bytes.reserve(sizes[i]);
    }
    auto& offsets = out[layout].bytes;
    word(offsets, version);
    for (auto length : plan.lengths)
        word(offsets, length);
    U pos = 0;
    pair = 0;
    for (unsigned i = 0; i < 7; ++i) {
        auto& bytes = out[i].bytes;
        end = pos + plan.lengths[i];
        auto copy = [&](U until) {
            while (pos < until) {
                const auto part = image.subspan(pos, std::min<U>(65536, until - pos));
                work.charge(part.size());
                bytes.insert(bytes.end(), part.begin(), part.end());
                pos += part.size();
            }
        };
        while (pair < n && plan.pairs[pair] < end) {
            work.charge();
            copy(plan.pairs[pair++]);
            word(offsets, pos);
            for (auto side : {hi, lo}) {
                const auto part = image.subspan(pos, 8);
                out[side].bytes.insert(out[side].bytes.end(), part.begin(), part.end());
                pos += 8;
            }
        }
        copy(end);
        bytes.resize(sizes[i], 0);
    }
    for (auto& chunk : out)
        chunk.sha256 = checksum(chunk.bytes, work);
    return out;
}
structure::shell::PlateBytes join(std::span<const CheckpointChunk> blocks, j1::EndpointLayout& plan,
                                  U cap, Work& work) {
    for (unsigned i = 0; i < names.size(); ++i) {
        const auto& c = blocks[i];
        require(c.name == names[i] && c.dtype == type(i) && c.shape.size() == 1 &&
                c.bytes.size() % 8 == 0 &&
                c.shape[0] == static_cast<std::int64_t>(c.bytes.size() / 8));
        require(c.sha256 == checksum(c.bytes, work));
    }
    Reader offsets{work, blocks[layout].bytes};
    require(offsets.word() == version, incompatible);
    U total = 0;
    for (auto& length : plan.lengths) {
        length = offsets.word();
        require(length <= cap - total, limit);
        total += length;
    }
    const auto n = offsets.bytes.size() / 8;
    require(n <= total / 16 && blocks[hi].bytes.size() == n * 8 &&
            blocks[lo].bytes.size() == n * 8);
    // Reject a forged size before reserving storage for the unsplit image.
    U remaining = total - 16 * n;
    for (unsigned i = 0; i < 7; ++i) {
        const auto size = blocks[i].bytes.size();
        remaining -= std::min<U>(remaining, size);
    }
    require(!remaining);
    work.reserve<U>(n);
    plan.pairs.reserve(n);
    while (!offsets.bytes.empty())
        plan.pairs.push_back(offsets.word());
    work.reserve<unsigned char>(total);
    structure::shell::PlateBytes image;
    require(total <= image.max_size(), limit);
    image.reserve(total);
    std::size_t pair = 0;
    for (unsigned i = 0; i < 7; ++i) {
        Reader data{work, blocks[i].bytes};
        const auto end = image.size() + plan.lengths[i];
        auto copy = [&](U until) {
            require(until >= image.size());
            while (image.size() < until) {
                const auto part = data.raw(std::min<U>(65536, until - image.size()));
                image.insert(image.end(), part.begin(), part.end());
            }
        };
        while (pair < n && plan.pairs[pair] < end) {
            const auto pos = plan.pairs[pair];
            require(end - pos >= 16);
            copy(pos);
            work.charge(16);
            for (auto side : {hi, lo}) {
                const auto part = Bytes(blocks[side].bytes).subspan(8 * pair, 8);
                image.insert(image.end(), part.begin(), part.end());
            }
            ++pair;
        }
        copy(end);
        require(data.bytes.size() < 8 &&
                std::ranges::all_of(data.bytes, [](auto x) { return x == 0; }));
    }
    require(pair == n);
    return image;
}
const j1::EndpointForcing& forcing(const J1RunView& run, aero::ReleaseEpoch epoch) {
    require(epoch.value && epoch.value <= run.forcing.size(), incompatible);
    return run.forcing[epoch.value - 1];
}
} // namespace
numeric::Result<Chunks> j1_chunks(const J1RunView& run, coupled::transfer::Key key,
                                  aero::ReleaseEpoch epoch, Bytes image,
                                  const numeric::ExecutionBudget& execution, StencilLimits limits,
                                  const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.chunks.work, stop};
        work.charge();
        const auto& force = forcing(run, epoch);
        auto endpoint = take(j1::restore_endpoint(run.model, key, epoch, force, image, run.replay,
                                                  limits.history, stop, &run.start));
        auto plan =
            take(j1::endpoint_layout(endpoint, force, run.replay, image, limits.history, stop));
        (void)take(execution.inspect(stop));
        auto blocks = split(image, plan, work, limits.chunks);
        auto environment = take(environment_chunk(
            std::min(limits.chunks.chunk_bytes, limits.chunks.total_bytes), stop));
        charge(limits.chunks, environment.bytes.size());
        charge(limits.chunks, 32);
        charge(limits.chunks, 32);
        auto out = take(
            endpoint_chunks(run.model, endpoint.action, endpoint.recovered, limits.chunks, stop));
        auto record = take(execution_chunk(image, execution, stop));
        out.insert(out.begin(), std::move(environment));
        out.insert(out.begin(), std::move(record.binding));
        out.push_back(std::move(record.budget));
        for (auto& c : blocks)
            out.push_back(std::move(c));
        return out;
    });
}
numeric::Result<RestartedJ1> resume_j1_chunks(const J1RunView& run,
                                              std::span<const CheckpointChunk> chunks,
                                              ResumeBudget budget, StencilLimits limits,
                                              const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.chunks.work, stop};
        work.charge();
        require(chunks.size() <= limits.chunks.chunks, limit);
        require(chunks.size() > names.size() + 3);
        const auto blocks = chunks.last(names.size());
        const auto& record = chunks[chunks.size() - blocks.size() - 1];
        require(chunks.front().name == "execution_binding_v1" &&
                chunks[1].name == "execution_environment_v1" && record.name == "resume-budget-v1");
        charge(limits.chunks, record.bytes.size());
        charge(limits.chunks, chunks.front().bytes.size());
        charge(limits.chunks, chunks[1].bytes.size());
        if (auto env = check_environment(chunks[1], stop); !env)
            throw env.error();
        for (const auto& c : blocks)
            charge(limits.chunks, c.bytes.size());
        j1::EndpointLayout plan;
        auto image = join(blocks, plan, limits.history.bytes, work);
        auto execution = take(resume_execution(record, chunks.front(), image, budget.validated,
                                               budget.current, budget.host_nanoseconds, stop));
        Reader header{work, image};
        (void)header.word();
        const aero::ReleaseEpoch epoch{header.word()};
        auto key = run.model.grid.key;
        key.trial = header.word();
        const auto& force = forcing(run, epoch);
        auto endpoint = take(j1::restore_endpoint(run.model, key, epoch, force, image, run.replay,
                                                  limits.history, stop, &run.start));
        require(plan == take(j1::endpoint_layout(endpoint, force, run.replay, image, limits.history,
                                                 stop)));
        const auto outputs = chunks.subspan(2, chunks.size() - 3 - blocks.size());
        auto verified = check_endpoint_chunks(run.model, endpoint.action, endpoint.recovered,
                                              outputs, limits.chunks, stop);
        if (!verified)
            throw verified.error();
        (void)take(execution.inspect(stop));
        return RestartedJ1{std::move(endpoint), std::move(execution)};
    });
}
} // namespace uvlas::io
