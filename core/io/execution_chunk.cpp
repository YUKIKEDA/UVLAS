#include "io/execution_chunk.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <new>
#include <string_view>
namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::ExecutionBudget;
using numeric::Failure;
using U = std::uint64_t;
using Bytes = std::span<const unsigned char>;
constexpr std::string_view name = "resume-budget-v1";
constexpr std::size_t size = 32;
constexpr std::string_view link_name = "execution_binding_v1";
using Hash = std::array<unsigned char, 32>;
numeric::Result<Hash> checksum(Bytes bytes, const std::stop_token& stop,
                               Bytes suffix = {}) noexcept {
    boost::hash2::sha2_256 hash;
    while (!bytes.empty()) {
        if (stop.stop_requested())
            return std::unexpected(Failure(Code::Cancelled, "execution.hash"));
        const auto part = bytes.first(std::min<std::size_t>(65536, bytes.size()));
        hash.update(part.data(), part.size());
        bytes = bytes.subspan(part.size());
    }
    if (!suffix.empty())
        hash.update(suffix.data(), suffix.size());
    Hash digest{};
    std::ranges::copy(hash.result(), digest.begin());
    return digest;
}
} // namespace
numeric::Result<ExecutionChunks> execution_chunk(Bytes image, const ExecutionBudget& execution,
                                                 const std::stop_token& stop) noexcept try {
    if (image.empty())
        return std::unexpected(Failure(Code::InvalidInput, "execution.image"));
    CheckpointChunk out{std::string(name), ChunkType::U64, {4}, {}, {}};
    out.bytes.reserve(size);
    auto record = execution.inspect(stop);
    if (!record)
        return std::unexpected(record.error());
    for (auto value : std::array<U, 4>{record->limit.nanoseconds, record->spent.nanoseconds,
                                       record->limit.iterations, record->spent.iterations}) {
        for (unsigned i = 0; i < 8; ++i) {
            out.bytes.push_back(static_cast<unsigned char>(value & 255U));
            value >>= 8;
        }
    }

    auto digest = checksum(out.bytes, stop);
    if (!digest)
        return std::unexpected(digest.error());
    out.sha256 = *digest;
    const auto hash = checksum(image, stop, out.bytes);
    if (!hash)
        return std::unexpected(hash.error());
    CheckpointChunk binding{
        std::string(link_name), ChunkType::U64, {4}, {hash->begin(), hash->end()}, {}};
    auto bound = checksum(binding.bytes, stop);
    if (!bound)
        return std::unexpected(bound.error());
    binding.sha256 = *bound;
    return ExecutionChunks{std::move(out), std::move(binding)};
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "execution.chunk"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "execution.chunk"));
}
numeric::Result<ExecutionBudget>
resume_execution(const CheckpointChunk& chunk, const CheckpointChunk& binding, Bytes image,
                 ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
                 std::optional<U> host, const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "execution.resume"));
    if (chunk.name != name || binding.name != link_name || chunk.dtype != ChunkType::U64 ||
        binding.dtype != ChunkType::U64)
        return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.schema"));
    if (chunk.shape.size() != 1 || chunk.shape.front() != 4 || binding.shape != chunk.shape ||
        binding.bytes.size() != size || chunk.bytes.size() != size || image.empty())
        return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.shape"));
    const auto hash = checksum(chunk.bytes, stop);
    if (!hash)
        return std::unexpected(hash.error());
    if (*hash != chunk.sha256)
        return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.hash"));
    auto word = [&](std::size_t j) {
        U v = 0;
        for (unsigned i = 0; i < 8; ++i)
            v |= U(chunk.bytes[j * 8 + i]) << (8 * i);
        return v;
    };
    const auto bound = checksum(binding.bytes, stop);
    if (!bound)
        return std::unexpected(bound.error());
    if (!word(0) || *bound != binding.sha256)
        return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.binding"));
    const auto expected = checksum(image, stop, chunk.bytes);
    if (!expected)
        return std::unexpected(expected.error());
    if (!std::ranges::equal(*expected, binding.bytes))
        return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.image"));
    const numeric::ExecutionRecord saved{{word(0), word(2)}, {word(1), word(3)}};
    auto result = ExecutionBudget::start(validated, current, saved, host);
    if (!result)
        return result;
    const auto now = result->inspect(stop);
    if (!now)
        return std::unexpected(now.error());
    return result;
}
namespace {
numeric::Result<std::string> search_image(const Fingerprints& ids,
                                          std::span<const CheckpointChunk> state,
                                          ManifestLimits cap,
                                          const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "flutter.budget"));
    if (cap.chunks < 3 || state.size() > cap.chunks - 2 || cap.total_bytes < 64 ||
        cap.chunk_bytes < 32 || !cap.axes)
        return std::unexpected(Failure(Code::ResourceExceeded, "flutter.budget"));
    cap.chunks -= 2;
    cap.total_bytes -= 64;
    bool schedule = false;
    for (const auto& chunk : state) {
        if (stop.stop_requested())
            return std::unexpected(Failure(Code::Cancelled, "flutter.budget"));
        if (chunk.name == name || chunk.name == link_name)
            return std::unexpected(Failure(Code::CheckpointCorrupt, "flutter.budget"));
        if (chunk.name == "flutter_queue_v1")
            schedule = true;
    }
    if (!schedule)
        return std::unexpected(Failure(Code::CheckpointCorrupt, "flutter.budget"));
    // encode_manifest checks payload hashes and orders by name. Never use
    // transient directory order or the spelling of an input file as a key.
    return encode_manifest(ids, state, cap, stop);
}
Bytes octets(const std::string& s) noexcept {
    return {reinterpret_cast<const unsigned char*>(s.data()), s.size()};
}
} // namespace
numeric::Result<ExecutionChunks> flutter_execution_chunks(const Fingerprints& ids,
                                                          std::span<const CheckpointChunk> state,
                                                          ManifestLimits cap,
                                                          const ExecutionBudget& budget,
                                                          const std::stop_token& stop) noexcept {
    auto image = search_image(ids, state, cap, stop);
    if (!image)
        return std::unexpected(image.error());
    return execution_chunk(octets(*image), budget, stop);
}
numeric::Result<ExecutionBudget> resume_flutter_execution(
    const Fingerprints& ids, std::span<const CheckpointChunk> state, ManifestLimits cap,
    const ExecutionChunks& saved, ExecutionBudget::Clock::time_point validated,
    numeric::ExecutionLimit current, std::optional<U> host, const std::stop_token& stop) noexcept {
    auto image = search_image(ids, state, cap, stop);
    if (!image)
        return std::unexpected(image.error());
    return resume_execution(saved.budget, saved.binding, octets(*image), validated, current, host,
                            stop);
}
} // namespace uvlas::io
