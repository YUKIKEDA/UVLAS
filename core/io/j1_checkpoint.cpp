#include "io/j1_checkpoint.hpp"
namespace uvlas::io {
numeric::Result<checkpoint_detail::SavedDirectory>
save_j1_checkpoint(const std::filesystem::path& parent, std::uint64_t number, const J1RunView& run,
                   coupled::transfer::Key key, aero::ReleaseEpoch epoch,
                   std::span<const unsigned char> image, const numeric::ExecutionBudget& execution,
                   J1CheckpointLimits limits, const std::stop_token& stop) noexcept {
    const auto ids = j1_fingerprints(run, limits.fields, stop);
    if (!ids)
        return std::unexpected(ids.error());
    const auto chunks = j1_chunks(run, key, epoch, image, execution, limits.stencil, stop);
    if (!chunks)
        return std::unexpected(chunks.error());
    return checkpoint_detail::commit(parent, number, *ids, *chunks, limits.directory, stop);
}
numeric::Result<RestartedJ1> resume_j1_checkpoint(const std::filesystem::path& parent,
                                                  checkpoint_detail::SavedDirectory saved,
                                                  const J1RunView& run, ResumeBudget budget,
                                                  J1CheckpointLimits limits,
                                                  const std::stop_token& stop) noexcept {
    const auto ids = j1_fingerprints(run, limits.fields, stop);
    if (!ids)
        return std::unexpected(ids.error());
    const auto loaded = checkpoint_detail::acquire(parent, saved, *ids, limits.directory, stop);
    if (!loaded)
        return std::unexpected(loaded.error());
    return resume_j1_chunks(run, loaded->chunks, budget, limits.stencil, stop);
}
} // namespace uvlas::io
