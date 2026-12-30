#include "io/j1_checkpoint.hpp"

#include "io/execution_limit.hpp"
#include "io/external_detail.hpp"
#include "io/si_indexed.hpp"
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
    return checkpoint_detail::commit(parent, number, *ids, *chunks, limits.directory, stop,
                                     limits.pinned);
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
namespace {
numeric::Result<RestartedJ1>
replay(const std::filesystem::path* selected, const CheckedCase& source, const SiRows& si,
       const J1RunView& run, numeric::ExecutionBudget::Clock::time_point validated,
       std::optional<std::uint64_t> host, CaseReplayLimits limits,
       std::optional<checkpoint_detail::RestartIssue>& issue, const std::stop_token& stop) noexcept
    try {
    using namespace schema_detail;

    issue.emplace();
    if (stop.stop_requested())
        throw Code::Cancelled;
    const auto& input = source.input();
    const auto& catalog = input.catalog();
    const auto root = ExternalAccess::root(catalog);
    const auto analysis = field(root, "analysis");
    issue->node = analysis.ordinal();
    check(tag(analysis) == "transient");
    const auto restart = root.find("restart");
    if (selected) {
        if (auto origin = input.check_origin(CaseUse::Resume); !origin)
            return std::unexpected(origin.error());
        check(!restart && root.find("initial"));
    } else
        check(restart.has_value());
    const auto resources = field(root, "resources");
    const auto wall = field(resources, "maximum_wall_seconds");
    issue->node = wall.ordinal();
    const auto converted = catalog.convert(si, wall, limits.conversion, stop);
    if (!converted)
        return std::unexpected(converted.error());
    const auto seconds = converted->original.materialize(limits.conversion.exact);
    if (!seconds)
        return std::unexpected(seconds.error());
    const auto count = field(resources, "maximum_total_iterations");
    issue->node = count.ordinal();
    const auto current = execution_limit(*seconds, integer(count));
    issue.reset();
    const auto timer = numeric::ExecutionBudget::start(validated, current, {}, host);
    if (!timer)
        return std::unexpected(timer.error());
    if (auto check_time = timer->inspect(stop); !check_time)
        return std::unexpected(check_time.error());
    // Certify every requested conversion, including the initial state.
    const auto targets = catalog.quantities();
    admit(targets.size() <= limits.requirements.rows);
    check(targets.size() == si.rows().size());
    for (std::size_t i = 0; i < targets.size(); ++i) {
        if (auto check_time = timer->inspect(stop); !check_time)
            return std::unexpected(check_time.error());
        const auto field_node = targets[i].field;
        if (field_node == wall)
            continue;
        auto value = read_detail::convert_at(ExternalAccess::document(catalog), si, field_node, i,
                                             limits.conversion, stop);
        if (!value) {
            issue.emplace();
            issue->node = field_node.ordinal();
            return std::unexpected(value.error());
        }
    }
    if (auto check_time = timer->inspect(stop); !check_time)
        return std::unexpected(check_time.error());
    const J1Requirements requirements{catalog, si, limits.conversion.token, limits.requirements};
    auto current_run = run;
    current_run.requirements = &requirements;
    const auto ids = j1_fingerprints(current_run, limits.fields, stop);
    if (!ids)
        return std::unexpected(ids.error());
    if (selected) {
        auto exact = checkpoint_detail::acquire_selected(*selected, *ids,
                                                         limits.acquisition.directory, stop);
        if (!exact)
            throw exact.error().code;
        return resume_j1_chunks(current_run, exact->chunks, {validated, current, host},
                                limits.stencil, stop);
    }
    const auto loaded =
        checkpoint_detail::acquire_case(input, *ids, limits.acquisition, issue, stop);
    if (!loaded)
        return std::unexpected(loaded.error());
    const auto budget = loaded->budget_for(input);
    if (!budget)
        return std::unexpected(budget.error());
    const auto mode = field(*restart, "compatibility");
    issue.emplace();
    issue->node = mode.ordinal();
    // No qualified V-STATE environment pair is installed. Never downgrade a request.
    if (loaded->compatibility != checkpoint_detail::Compatibility::SameEnvironmentBitwise)
        throw Code::CheckpointIncompatible;
    if (budget->size() != 0) {
        issue->node = budget->ordinal();
        throw Code::InvalidInput;
    }
    auto result = resume_j1_chunks(current_run, loaded->directory.chunks,
                                   {validated, current, host}, limits.stencil, stop);
    if (!result && result.error().code == Code::CheckpointIncompatible) {
        if (!std::string_view(result.error().operation.data()).starts_with("environment."))
            issue->node = field(*restart, "directory").ordinal();
        throw Code::CheckpointIncompatible;
    }
    issue.reset();
    return result;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "Recover"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "Recover"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "Recover"));
}
} // namespace
numeric::Result<RestartedJ1> resume_j1_case(const CheckedCase& source, const SiRows& si,
                                            const J1RunView& run,
                                            numeric::ExecutionBudget::Clock::time_point validated,
                                            std::optional<std::uint64_t> host,
                                            CaseReplayLimits limits,
                                            std::optional<checkpoint_detail::RestartIssue>& issue,
                                            const std::stop_token& stop) noexcept {
    return replay(nullptr, source, si, run, validated, host, limits, issue, stop);
}
numeric::Result<RestartedJ1>
resume_j1_standalone(const std::filesystem::path& checkpoint, const CheckedCase& source,
                     const SiRows& si, const J1RunView& run,
                     numeric::ExecutionBudget::Clock::time_point validated,
                     std::optional<std::uint64_t> host, CaseReplayLimits limits,
                     const std::stop_token& stop) noexcept {
    std::optional<checkpoint_detail::RestartIssue> issue;
    return replay(&checkpoint, source, si, run, validated, host, limits, issue, stop);
}
} // namespace uvlas::io
