#pragma once
#include "io/checkpoint_chunk.hpp"
#include "io/document.hpp"

#include <stop_token>
namespace uvlas::io {
// IO4-06, in checkpoint_detail::Group order. No defaults from a stored
// manifest: the reader must supply its own prepared fingerprints.
using Fingerprints = std::array<SourceDigest, 7>;
struct ManifestLimits {
    InputLimits json;
    std::uint64_t storage, chunks, axes, chunk_bytes, total_bytes;
};
struct ChunkSpec {
    std::string name;
    ChunkType dtype;
    std::vector<std::int64_t> shape;
    std::uint64_t bytes;
    SourceDigest sha256;
    bool operator==(const ChunkSpec&) const = default;
};
[[nodiscard]] numeric::Result<std::string>
encode_manifest(const Fingerprints&, std::span<const CheckpointChunk>, ManifestLimits,
                const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<std::vector<ChunkSpec>>
decode_manifest(const Fingerprints&, std::span<const std::byte>, ManifestLimits,
                const std::stop_token& stop = {}) noexcept;
// The exact bytes acquired from the selected handle must pass before parsing.
[[nodiscard]] numeric::Result<void> check_declaration(std::span<const std::byte>,
                                                      const SourceDigest&, ManifestLimits,
                                                      const std::stop_token& stop = {}) noexcept;
// Verify a complete independently loaded collection, in arbitrary order.
// Its caller owns all payloads and publishes them only on success.
[[nodiscard]] numeric::Result<void> verify_chunks(std::span<const ChunkSpec>,
                                                  std::span<const CheckpointChunk>, ManifestLimits,
                                                  const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
