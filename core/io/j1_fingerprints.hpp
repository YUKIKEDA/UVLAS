#pragma once
#include "coupled/advance_j1.hpp"
#include "coupled/endpoint_history.hpp"
#include "io/checkpoint_fields.hpp"
#include "io/checkpoint_manifest.hpp"

namespace uvlas::io {
struct J1Requirements {
    const FieldCatalog& catalog;
    const SiRows& rows;
    TokenLimits tokens;
    checkpoint_detail::RequirementLimits limits;
};
// Prepared J1 fixed-grid run with one forcing sample at every endpoint.
// Initial conditions are independent of the saved predecessor. This is
// the internal SI solver contract, not the public Case/SI mapping.
struct J1RunView {
    const coupled::j1::TransientModel& model;
    coupled::j1::InitialForcing start;
    std::span<const coupled::j1::EndpointForcing> forcing;
    const coupled::j1::EndpointPolicy& replay;
    const coupled::j1::AdvanceLimits& advance;
    const J1Requirements* requirements = nullptr;
};
[[nodiscard]] numeric::Result<Fingerprints>
j1_fingerprints(const J1RunView&, structure::PgTraceLimits,
                const std::stop_token& stop = {}) noexcept;
struct J1ManifestLimits {
    structure::PgTraceLimits fields;
    ManifestLimits manifest;
};
[[nodiscard]] numeric::Result<std::string>
encode_j1_manifest(const J1RunView&, std::span<const CheckpointChunk>, J1ManifestLimits,
                   const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<std::vector<ChunkSpec>>
decode_j1_manifest(const J1RunView&, std::span<const std::byte>, const SourceDigest& declared,
                   J1ManifestLimits, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
