#include "io/environment_chunk.hpp"

#include "app/build_info.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <span>
namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
using U = std::uint64_t;
constexpr auto name = "execution_environment_v1";
constexpr U max_bytes = 65536;
auto digest(std::span<const unsigned char> bytes) noexcept {
    boost::hash2::sha2_256 hash;
    hash.update(bytes.data(), bytes.size());
    std::array<unsigned char, 32> result{};
    std::ranges::copy(hash.result(), result.begin());
    return result;
}
} // namespace
numeric::Result<CheckpointChunk> environment_chunk(U cap, const std::stop_token& stop) noexcept
    try {
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "environment.save"));
    auto info = app::build_info();
    if (!info)
        return std::unexpected(info.error());
    if (!info->comparable)
        return std::unexpected(Failure(Code::CheckpointIncompatible, "environment.source"));
    const auto n = info->json.size();
    if (n > max_bytes - 16)
        return std::unexpected(Failure(Code::ResourceExceeded, "environment.size"));
    const auto bytes = 16 + ((n + 7) / 8) * 8;
    if (bytes > cap)
        return std::unexpected(Failure(Code::ResourceExceeded, "environment.size"));
    CheckpointChunk out{name, ChunkType::U64, {static_cast<std::int64_t>(bytes / 8)}, {}, {}};
    out.bytes.reserve(bytes);
    for (auto v : std::array<U, 2>{1, n}) {
        for (unsigned i = 0; i < 8; ++i) {
            out.bytes.push_back(static_cast<unsigned char>(v & 255U));
            v >>= 8;
        }
    }
    out.bytes.insert(out.bytes.end(), info->json.begin(), info->json.end());
    out.bytes.resize(bytes);
    out.sha256 = digest(out.bytes);
    return out;
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "environment.save"));
} catch (...) {
    return std::unexpected(Failure(Code::Unsupported, "environment.save"));
}
numeric::Result<void> check_environment(const CheckpointChunk& c,
                                        const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "environment.resume"));
    if (c.name != name || c.dtype != ChunkType::U64)
        return std::unexpected(Failure(Code::CheckpointIncompatible, "environment.schema"));
    const auto size = c.bytes.size();
    if (size < 24 || size > max_bytes || size % 8 || c.shape.size() != 1 ||
        c.shape.front() != static_cast<std::int64_t>(size / 8) || digest(c.bytes) != c.sha256)
        return std::unexpected(Failure(Code::CheckpointCorrupt, "environment.chunk"));
    auto word = [&](unsigned start) {
        U value = 0;
        for (unsigned i = 0; i < 8; ++i)
            value |= U(c.bytes[start + i]) << (8 * i);
        return value;
    };
    if (word(0) != 1)
        return std::unexpected(Failure(Code::CheckpointIncompatible, "environment.version"));
    const auto n = word(8);
    if (n > size - 16 || size - 16 - n >= 8 ||
        !std::ranges::all_of(std::span(c.bytes).subspan(16 + n), [](auto b) { return b == 0; }))
        return std::unexpected(Failure(Code::CheckpointCorrupt, "environment.length"));
    auto current = environment_chunk(max_bytes, stop);
    if (!current)
        return std::unexpected(current.error());
    if (current->bytes != c.bytes)
        return std::unexpected(Failure(Code::CheckpointIncompatible, "environment.compare"));
    return {};
}
} // namespace uvlas::io
