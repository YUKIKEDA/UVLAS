#pragma once
#include "io/references.hpp"
#include "io/static_input.hpp"

namespace uvlas::io {
struct StaticFileLimits {
    StaticInputLimits input;
    FileLimits case_file, si_file, total;
    // Sum of the native host path lengths in bytes, before any conversion.
    std::uint64_t path_bytes;
};
// Host paths are independent. Neither is a FileRef relative to the other.
// Snapshots share the input document budget and include the final EOF probes
// in the request and read counts. External references are not expanded.
[[nodiscard]] numeric::Result<StaticInput>
prepare_static_files(const std::filesystem::path& case_path, const std::filesystem::path& si_path,
                     const StaticFileLimits&, const std::stop_token& stop = {}) noexcept;
// Use the loaded Case identity and document. input.case_id must match it.
// Only the SI path and reads count against path_bytes and total. No Case
// parser runs, but all seven document quotas and catalog limits still apply.
[[nodiscard]] numeric::Result<StaticInput>
prepare_static_files(const ReferenceInput& source, const std::filesystem::path& si_path,
                     const StaticFileLimits&, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
