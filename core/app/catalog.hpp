#pragma once
#include "io/references.hpp"
#include "io/si_catalog.hpp"

namespace uvlas::app {
// Static host admission only. These limits do not supply any SI tolerance.
inline constexpr std::uint64_t source_bytes = 8ULL << 20, nodes = 256ULL << 10,
                               memory_bytes = 256ULL << 20;
inline constexpr io::AcquisitionLimits acquisition{
    {source_bytes, 128, nodes, nodes, 65536, 1024, source_bytes, io::Admission::EstimateAdmission,
     memory_bytes},
    {{1024, 1024, 16, 1000000}, 128, 1ULL << 46, nodes, nodes, nodes, 4096, source_bytes},
    {source_bytes, source_bytes + 1, source_bytes + 1, source_bytes}};
inline constexpr io::SiCatalogLimits output{acquisition.catalog.quantities,
                                            acquisition.catalog.pointer_bytes,
                                            acquisition.catalog.total_path_bytes, source_bytes};
[[nodiscard]] inline numeric::Result<io::ReferenceInput>
load_case(const std::filesystem::path& path, const std::stop_token& stop = {}) noexcept {
    io::DocumentBudget budget{memory_bytes};
    std::optional<io::ReferenceIssue> issue;
    return io::ReferenceInput::file(path, {1}, acquisition, budget, stop, issue);
}
[[nodiscard]] inline numeric::Result<std::string>
catalog(const io::ReferenceInput& input, const std::stop_token& stop = {}) noexcept {
    return io::si_catalog(input.catalog(), output, stop);
}
} // namespace uvlas::app
