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
constexpr std::string_view name = "execution_budget_ns_iterations_v1";
constexpr std::size_t size = 72;
using Hash = std::array<unsigned char, 32>;
numeric::Result<Hash> checksum(Bytes bytes, const std::stop_token& stop) noexcept {
    boost::hash2::sha2_256 hash;
    while (!bytes.empty()) {
        if (stop.stop_requested())
            return std::unexpected(Failure(Code::Cancelled, "execution.hash"));
        const auto part = bytes.first(std::min<std::size_t>(65536, bytes.size()));
        hash.update(part.data(), part.size());
        bytes = bytes.subspan(part.size());
    }
    Hash digest{};
    std::ranges::copy(hash.result(), digest.begin());
    return digest;
}
} // namespace
numeric::Result<CheckpointChunk> execution_chunk(Bytes image, const ExecutionBudget& execution,
                                                 const std::stop_token& stop) noexcept try {
    if (image.empty())
        return std::unexpected(Failure(Code::InvalidInput, "execution.image"));
    auto hash = checksum(image, stop);
    if (!hash)
        return std::unexpected(hash.error());
    CheckpointChunk out{std::string(name), ChunkType::U64, {9}, {}, {}};
    out.bytes.reserve(size);
    auto record = execution.inspect(stop);
    if (!record)
        return std::unexpected(record.error());
    for (auto value : std::array<U, 5>{1, record->limit.nanoseconds, record->limit.iterations,
                                       record->spent.nanoseconds, record->spent.iterations}) {
        for (unsigned i = 0; i < 8; ++i) {
            out.bytes.push_back(static_cast<unsigned char>(value & 255U));
            value >>= 8;
        }
    }
    out.bytes.insert(out.bytes.end(), hash->begin(), hash->end());
    auto digest = checksum(out.bytes, stop);
    if (!digest)
        return std::unexpected(digest.error());
    out.sha256 = *digest;
    return out;
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "execution.chunk"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "execution.chunk"));
}
numeric::Result<ExecutionBudget> resume_execution(const CheckpointChunk& chunk, Bytes image,
                                                  ExecutionBudget::Clock::time_point validated,
                                                  numeric::ExecutionLimit current,
                                                  std::optional<U> host,
                                                  const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "execution.resume"));
    if (chunk.name != name || chunk.dtype != ChunkType::U64)
        return std::unexpected(Failure(Code::CheckpointIncompatible, "execution.schema"));
    if (chunk.shape.size() != 1 || chunk.shape.front() != 9 || chunk.bytes.size() != size ||
        image.empty())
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
    if (word(0) != 1)
        return std::unexpected(Failure(Code::CheckpointIncompatible, "execution.version"));
    const auto expected = checksum(image, stop);
    if (!expected)
        return std::unexpected(expected.error());
    if (!std::ranges::equal(*expected, Bytes(chunk.bytes).last(32)))
        return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.image"));
    const numeric::ExecutionRecord saved{{word(1), word(2)}, {word(3), word(4)}};
    auto result = ExecutionBudget::start(validated, current, saved, host);
    if (!result)
        return result;
    const auto now = result->inspect(stop);
    if (!now)
        return std::unexpected(now.error());
    return result;
}
} // namespace uvlas::io
