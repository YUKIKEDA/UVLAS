#pragma once

#include "io/checkpoint_directory.hpp"

#include <uvlas/numerics/precision.hpp>

namespace uvlas::structure::detail {
class PgFlatReducedSystem;
}

namespace uvlas::coupling::detail {

inline constexpr std::string_view checkpoint_flat_projected_rhs_high_name = "flat-rhs-hi-v2";
inline constexpr std::string_view checkpoint_flat_projected_rhs_low_name = "flat-rhs-lo-v2";

struct CheckpointFlatProjectedRhs {
    io::detail::CheckpointChunk high;
    io::detail::CheckpointChunk low;
};

/// Record the reduced system's retained high and low words in separate F64
/// [free_xyz_rows] chunks. Each plane uses the same free-column order.
[[nodiscard]] core::Result<CheckpointFlatProjectedRhs>
encode_checkpoint_flat_projected_rhs(const structure::detail::PgFlatReducedSystem&,
                                     io::detail::CheckpointChunkLimits, core::ResourcePlan&,
                                     const std::stop_token&) noexcept;

/// Match both authenticated planes to the receiving system, then give the loaded
/// words fresh ownership and the caller's new numerical generation.
[[nodiscard]] core::Result<numerics::PrecisionBuffer<double>>
read_checkpoint_flat_projected_rhs(const io::detail::LoadedCheckpointDirectory&,
                                   const structure::detail::PgFlatReducedSystem&,
                                   core::NumericalGeneration, io::detail::CheckpointChunkLimits,
                                   core::ResourcePlan&, const std::stop_token&) noexcept;

} // namespace uvlas::coupling::detail
