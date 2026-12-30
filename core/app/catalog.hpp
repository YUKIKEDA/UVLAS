#pragma once
#include "io/checked_case.hpp"
#include "io/si_catalog.hpp"
#include "numeric/owned_array.hpp"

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
// The Case limit is not trusted during acquisition. Capture under the host
// cap and carry the actual payload into each independent structural run.
template <class Read>
[[nodiscard]] numeric::Result<io::CheckedCase> capture(Read read,
                                                       const std::stop_token& stop) noexcept try {
    numeric::ArrayBudget arrays(memory_bytes);
    io::DocumentBudget budget{memory_bytes};
    std::optional<io::ReferenceIssue> issue;
    auto parent = read(budget, issue);
    if (!parent)
        return std::unexpected(parent.error());
    constexpr std::uint64_t total = 128ULL << 20;
    constexpr io::SnapshotLimits limits{4096,
                                        4096,
                                        source_bytes,
                                        1,
                                        100000000,
                                        {total, total + 1, total + 1, total},
                                        {total, total + 4096, total + 4096, total}};
    auto loaded = io::LoadedCase::capture(std::move(*parent), limits, budget, stop, issue);
    if (!loaded)
        return std::unexpected(loaded.error());
    constexpr io::CheckedLimits formats{
        {acquisition.input, acquisition.catalog.token, {16384, 100000}, 100000000},
        {total, nodes, nodes, 8 * nodes, 4 * nodes, 4 * nodes, 100000000},
        {total, 4 * nodes, 4 * nodes, 16 * nodes, 8 * nodes, 100000000},
        100000000};
    return io::CheckedCase::check(std::move(*loaded), formats, budget, stop);
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "case.arrays"));
}
[[nodiscard]] inline numeric::Result<io::CheckedCase>
load_case(const std::filesystem::path& path, const std::stop_token& stop = {}) noexcept {
    return capture(
        [&](auto& budget, auto& issue) {
            return io::ReferenceInput::file(path, {1}, acquisition, budget, stop, issue);
        },
        stop);
}
[[nodiscard]] inline numeric::Result<io::CheckedCase>
load_memory(std::span<const std::byte> bytes,
            const std::optional<std::filesystem::path>& root) noexcept {
    return capture(
        [&](auto& budget, auto& issue) {
            return io::ReferenceInput::memory(bytes, {1}, root, acquisition, budget, {}, issue);
        },
        {});
}
[[nodiscard]] inline numeric::Result<std::string>
catalog(const io::CheckedCase& input, const std::stop_token& stop = {}) noexcept {
    return io::si_catalog(input.input().catalog(), output, stop);
}
} // namespace uvlas::app
