#pragma once

#include "io/case_history.hpp"
#include "io/checkpoint_directory.hpp"
#include "io/execution_chunk.hpp"
#include "io/flutter_fingerprints.hpp"
#include "io/flutter_queue_chunk.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <fstream>

namespace uvlas::io::anchor_test {
// The fixture has one branch and three prescribed speeds. These independent
// keys stand in for the accepted spectra; this tests equilibrium restart only.
inline void run(const CheckedCase& source, const std::filesystem::path& si,
                const StaticFileLimits& files, StaticRunLimits cfg,
                const coupled::j1::TransientControls& controls, const BranchCorrection& arc,
                structure::PgTraceLimits trace, numeric::ExecutionBudget::Clock::time_point start) {
    namespace disk = checkpoint_detail;
    using U = std::uint64_t;
    using numeric::ExecutionBudget;
    constexpr U original = 1ULL << 20, capacity = 4ULL << 20;
    constexpr ManifestLimits manifest{
        {100000, 64, 10000, 10000, 4096, 128, 100000, Admission::EstimateAdmission, 1ULL << 30},
        1ULL << 25,
        8,
        3,
        capacity,
        capacity};
    constexpr disk::DirectoryLimits plan{manifest, 32, 32, 1ULL << 26, 1ULL << 26};
    constexpr FlutterQueueLimits limits{16384, 100, 100};
    auto search = prepare_flutter_search(source, si, files);
    REQUIRE(search);
    auto queue = FlutterQueue::make(*search, limits);
    REQUIRE(queue);
    const auto root = std::filesystem::current_path();
    const bool resumed = std::filesystem::exists(root / "restart");
    auto key = [](U speed) { return coupled::transfer::Key{3, speed - 5, 1, 5, 6}; };
    FlutterProgress initial;
    initial.start = start;
    auto point = [&](U speed, const FlutterProgress& state) {
        return prepare_flutter_point(source, si, files, 1, speed, {}, state);
    };
    const auto first = point(resumed ? 7 : 6, initial);
    REQUIRE(first);
    const auto computed = flutter_fingerprints(*first, cfg, controls, arc, trace,
                                               {10000, 1ULL << 24, 10000000, arc.each});
    REQUIRE(computed);
    const auto& ids = *computed;
    const auto policy = first->numerics().execution;
    REQUIRE(policy.iterations == 1000);
    REQUIRE(policy.nanoseconds == 3600000000000ULL);
    auto clock = ExecutionBudget::start(start, policy);
    REQUIRE(clock);
    CaseHistory::Parent parent;
    if (resumed) {
        auto loaded = disk::acquire_selected(root / "checkpoint-7", ids, plan);
        REQUIRE(loaded);
        REQUIRE(loaded->saved.number == 7);
        auto block = [&](std::string_view name) -> const CheckpointChunk& {
            const auto item = std::ranges::find(loaded->chunks, name, &CheckpointChunk::name);
            REQUIRE(item != loaded->chunks.end());
            return *item;
        };
        ExecutionChunks spent{block("resume-budget-v1"), block("execution_binding_v1")};
        std::erase_if(loaded->chunks, [&](const auto& c) {
            return c.name == spent.budget.name || c.name == spent.binding.name;
        });
        REQUIRE(loaded->chunks.size() == 2);
        clock = resume_flutter_execution(ids, loaded->chunks, manifest, spent, start, policy);
        REQUIRE(clock);
        const std::array<FlutterTrial, 2> keys{
            {{search->source.digest, search->requirements.digest, search->step, 1, 1, 0, {}, 6},
             {search->source.digest, search->requirements.digest, search->step, 1, 2, 1,
              Rational(6), 7}}};
        queue =
            resume_flutter_queue(*search, limits, keys, block("flutter_queue_v1"), trace, capacity);
        REQUIRE(queue);
        const FlutterProgress history(*clock);
        REQUIRE(history.iterations == 11);
        REQUIRE(history.start == start);
        auto input = point(7, history);
        REQUIRE(input);
        REQUIRE(input->numerics().execution.iterations == policy.iterations - 11);
        REQUIRE(input->numerics().execution.nanoseconds == clock->window().available_nanoseconds);
        REQUIRE(input->numerics().execution.nanoseconds < policy.nanoseconds);
        auto restored = CaseHistory::restore_anchor(*input, key(7), cfg,
                                                    block("flutter_anchor_v1_1"), trace, capacity);
        REQUIRE(restored);
        parent = std::move(*restored);
        REQUIRE(parent->speed() == 7);
        REQUIRE(parent->tangent());
    }
    FlutterProgress progress(*clock);
    std::ofstream visited(root / "visited");
    for (;;) {
        const auto request = queue->next();
        REQUIRE(request);
        if (!*request)
            break;
        const auto& trial = **request;
        const U speed = trial.speed.convert_to<U>();
        REQUIRE(trial.speed == speed);
        REQUIRE(trial.attempt == key(speed).generation);
        REQUIRE(trial.branch == 1);
        REQUIRE(trial.from.has_value() == bool(parent));
        if (parent)
            REQUIRE(*trial.from == parent->speed());
        auto input = point(speed, progress);
        REQUIRE(input);
        REQUIRE(input->validated_at() == start);
        REQUIRE(input->numerics().execution.iterations == policy.iterations - progress.iterations);
        REQUIRE(input->numerics().execution.nanoseconds == clock->window().available_nanoseconds);
        visited << speed << '\n';
        REQUIRE(visited);
        auto result =
            parent ? CaseHistory::continue_flutter(std::move(*input), key(speed), cfg, controls,
                                                   *parent, {}, speed == 7 ? &arc : nullptr)
                   : CaseHistory::prepare_flutter(std::move(*input), key(speed), cfg, controls);
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        auto record = (*result)->execution();
        REQUIRE(record);
        progress.iterations += record->spent.iterations;
        parent = (*result)->anchor();
        REQUIRE(parent);
        REQUIRE(queue->submit(trial, trial.from ? FlutterReport::Corrected : FlutterReport::Seed));
        if (speed == 6)
            continue;
        REQUIRE(progress.iterations == (speed == 7 ? 11 : 16));
        const auto shortfall = CaseHistory::save_anchor(*parent, trace, original);
        REQUIRE_FALSE(shortfall);
        REQUIRE(shortfall.error().code == numeric::Code::ResourceExceeded);
        auto saved = CaseHistory::save_anchor(*parent, trace, capacity);
        REQUIRE(saved);
        auto pending = flutter_queue_chunk(*queue, trace, capacity);
        REQUIRE(pending);
        std::vector<CheckpointChunk> state;
        state.push_back(std::move(*saved));
        state.push_back(std::move(*pending));
        auto budget = progress.checkpoint_budget();
        REQUIRE(budget);
        auto execution = flutter_execution_chunks(ids, state, manifest, *budget);
        REQUIRE(execution);
        state.push_back(std::move(execution->budget));
        state.push_back(std::move(execution->binding));
        REQUIRE(disk::commit(root, speed, ids, state, plan));
    }
    REQUIRE(progress.iterations == 16);
    REQUIRE(parent);
    REQUIRE(parent->speed() == 8);
}
} // namespace uvlas::io::anchor_test
