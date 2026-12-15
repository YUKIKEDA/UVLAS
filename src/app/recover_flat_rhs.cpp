#include "recover_flat_rhs.hpp"

#include "checkpoint_si_requirements.hpp"
#include "coupling/case_flat_checkpoint_groups.hpp"
#include "coupling/checkpoint_execution_environment.hpp"
#include "coupling/checkpoint_flat_projected_rhs.hpp"
#include "flat_replay_profile.hpp"
#include "schema_identity.hpp"
#include "si_host_limits.hpp"

#include <algorithm>

namespace uvlas::app {
namespace {
// Four environment records and the two planes of pg-flat-rhs-v2. Only
// standalone recovery carries the additional resume-budget-v1 record.
constexpr core::Index flat_chunks = 6;
constexpr core::Index standalone_chunks = flat_chunks + 1;
} // namespace

core::Result<numerics::PrecisionBuffer<double>>
recover_flat_rhs(const FlatRhsRecoveryInput& input, io::SourceId manifest_source,
                 core::NumericalGeneration generation, const CaseCheckpointEnvelopeLimits& limits,
                 io::detail::CheckpointRuntimeImageLimits images, const std::stop_token& stop,
                 io::detail::CaseCheckpointDirectoryDiagnostic* diagnostic) noexcept {
    using Code = core::FailureCode;
    using Stage = io::detail::CaseCheckpointDirectoryStage;
    const auto fail = [](Code code) {
        return std::unexpected(core::Failure{code, core::Operation::Recover});
    };
    if (diagnostic)
        *diagnostic = {};
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    const auto& launch = input.launch;
    const auto& clock = launch.prepared.clock;
    if (!launch.memory || !clock.ready_for(launch.validated.identity, stop))
        return fail(Code::StaleGeneration);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    auto& plan = *launch.memory;
    const auto source = input.chart.static_source();
    const auto chart = input.chart.chart().identity();
    if (!source || !io::detail::same_identity(*source, launch.validated.identity) || !chart ||
        *chart != input.system.chart())
        return fail(Code::StaleGeneration);
    if (input.chart.patch_count() != 1)
        return fail(Code::InvalidInput);
    const auto patch = input.chart.patch(0);
    if (!patch)
        return fail(Code::InvalidInput);
    const auto gram = (*patch)->fixed_gram_execution();
    if (!gram)
        return fail(Code::InvalidInput);
    const auto loaded =
        read_case_checkpoint_envelope(launch.validated, launch.prepared.source, manifest_source,
                                      input.groups, limits, plan, stop, diagnostic);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (!loaded)
        return std::unexpected(loaded.error());

    if (loaded->manifest.size() != flat_chunks)
        return fail(Code::CheckpointCorrupt);
    const auto acquired = launch.validated.input.view();
    if (!acquired)
        return fail(Code::StaleGeneration);
    const auto root = acquired->schema.root();
    if (!root || !root->restart)
        return fail(Code::InvalidInput);
    const auto restart = root->restart->record();
    if (diagnostic)
        diagnostic->stage = Stage::Compatibility;
    // No authenticated V-STATE entry exists for cross-environment recovery.
    if (restart.compatibility.text() != "same_environment_bitwise" || restart.budget.size() != 0)
        return fail(Code::CheckpointIncompatible);
    const auto verified = coupling::detail::verify_checkpoint_execution_environment(
        *loaded, {.gram = &*gram}, images, limits.manifest.chunk, plan, stop);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (!verified)
        return std::unexpected(verified.error());

    if (diagnostic)
        diagnostic->stage = Stage::Envelope;
    auto result = coupling::detail::read_checkpoint_flat_projected_rhs(
        *loaded, input.system, generation, limits.manifest.chunk, plan, stop);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (result && diagnostic)
        *diagnostic = {};
    return result;
}

core::Result<PendingFlatRhs> admit_standalone_flat_rhs(const StaticCaseRecoveryLaunch& launch,
                                                       const std::filesystem::path& directory,
                                                       io::SourceId source,
                                                       const CaseCheckpointEnvelopeLimits& limits,
                                                       const std::stop_token& stop) noexcept {
    namespace cp = io::detail;
    using Groups = coupling::detail::CaseFlatCheckpointGroups;
    constexpr auto operation = core::Operation::Recover;
    const auto& clock = launch.prepared.clock;
    if (!launch.memory || !clock.ready_for(launch.validated.identity, stop))
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    auto& memory = *launch.memory;
    const auto version = Groups::version_digest(memory, operation, stop);
    if (!version)
        return std::unexpected(version.error());
    const cp::CheckpointFingerprintRecord record{
        "pg-flat-rhs-v2", version->bytes.size(), &*version,
        [](const auto& row, cp::CheckpointFingerprintSink& sink) noexcept {
            return sink.write(static_cast<const io::SourceDigest*>(row.source)->bytes);
        }};
    Groups::Groups groups{};
    groups.back() = {1, std::span{&record, 1}};
    const auto framed = cp::frame_resume_checkpoint_fingerprints(
        launch.prepared.source, groups, si_host_limits(stop), limits.fingerprints, memory,
        operation, stop);
    if (!framed)
        return std::unexpected(framed.error());
    auto snapshot = cp::PendingCheckpoint::read(directory, source, framed->version, limits.manifest,
                                                limits.directory.container, memory, stop);
    if (!snapshot)
        return std::unexpected(snapshot.error());
    const auto current = clock.resume_limits();
    if (!current)
        return std::unexpected(current.error());
    auto budget =
        ResumeBudget::restore(snapshot->budget(), {0, true}, *current, clock.elapsed_ns(), stop);
    if (!budget)
        return std::unexpected(budget.error());
    // Input-independent invariants of pg-flat-rhs-v2 are available before
    // constructing a basis or tangent. Never expose physical bytes here.
    using Type = cp::CheckpointDtype;
    const auto length = [&](std::string_view name, Type type = Type::U64) {
        return snapshot->required_finite_vector_length(name, type, stop);
    };
    const auto high = length(coupling::detail::checkpoint_flat_projected_rhs_high_name, Type::F64);
    const auto low = length(coupling::detail::checkpoint_flat_projected_rhs_low_name, Type::F64);
    const auto build = length(cp::checkpoint_build_record_name);
    if (snapshot->chunk_count() != standalone_chunks || !high || !low || *high != *low ||
        *high % 3 != 0 || !build || *build <= cp::checkpoint_build_record_header_words ||
        length(cp::checkpoint_pg_gram_execution_name) != cp::checkpoint_pg_gram_execution_words ||
        length(cp::checkpoint_thread_controls_name) != cp::checkpoint_thread_controls_words ||
        length(cp::checkpoint_runtime_images_name) != cp::checkpoint_runtime_images_words)
        return std::unexpected(core::Failure{stop.stop_requested()
                                                 ? core::FailureCode::Cancelled
                                                 : core::FailureCode::CheckpointCorrupt,
                                             operation});
    return PendingFlatRhs{std::move(*snapshot), budget->execution_limit_ns()};
}

core::Result<StandaloneFlatRhs> recover_standalone_flat_rhs(
    const StandaloneFlatInput& input, PendingFlatRhs&& pending,
    core::NumericalGeneration generation, const CaseCheckpointEnvelopeLimits& limits,
    io::detail::CheckpointRuntimeImageLimits images, const std::stop_token& stop) noexcept {
    namespace cp = io::detail;
    constexpr auto operation = core::Operation::Recover;
    using Code = core::FailureCode;
    const auto fail = [](Code code) {
        return std::unexpected(core::Failure{code, core::Operation::Recover});
    };
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    const auto& launch = input.launch;
    const auto& clock = launch.prepared.clock;
    const auto& prepared = launch.prepared.source;
    const auto& identity = launch.validated.identity;
    if (!launch.memory || !clock.ready_for(identity, stop))
        return fail(Code::StaleGeneration);
    if (const auto admitted = clock.admit(pending.execution_limit_ns); !admitted)
        return std::unexpected(admitted.error());
    auto& memory = *launch.memory;
    const auto owner = prepared.source_case();
    const auto acquired = launch.validated.input.view();
    if (!owner || !acquired)
        return fail(Code::StaleGeneration);
    const auto same = [&](const auto& key) { return key && cp::same_identity(*key, identity); };
    const auto chart = input.state.chart.chart().identity();
    if (!same(owner->get().identity()) || !same(acquired->schema.identity()) ||
        !same(input.state.chart.static_source()) || !chart ||
        *chart != input.state.system().chart())
        return fail(Code::StaleGeneration);
    const auto root = owner->get().root();
    if (!root || root->restart || input.state.chart.patch_count() != 1)
        return fail(Code::InvalidInput);
    if (memory.byte_limit() > root->resources.record().maximum_memory_bytes.unsigned_value())
        return fail(Code::ResourceExceeded);
    const auto patch = input.state.chart.patch(0);
    if (!patch)
        return fail(Code::InvalidInput);
    const auto gram = (*patch)->fixed_gram_execution();
    if (!gram)
        return fail(Code::InvalidInput);
    const auto physical = coupling::detail::CaseFlatCheckpointGroups::prepare(
        prepared, input.state, memory, operation, stop);
    if (!physical)
        return std::unexpected(physical.error());
    const auto groups = physical->groups();
    const auto expected = cp::frame_resume_checkpoint_fingerprints(
        prepared, groups, si_host_limits(stop), limits.fingerprints, memory, operation, stop);
    if (!expected)
        return std::unexpected(expected.error());
    if (const auto admitted = clock.admit(pending.execution_limit_ns); !admitted)
        return std::unexpected(admitted.error());
    const auto saved = pending.snapshot.budget();
    const auto loaded = std::move(pending.snapshot).release(*expected, stop);
    if (!loaded)
        return std::unexpected(loaded.error());
    const auto current = clock.resume_limits();
    if (!current)
        return std::unexpected(current.error());
    auto budget = ResumeBudget::restore(saved, {0, true}, *current, clock.elapsed_ns(), stop);
    if (!budget)
        return std::unexpected(budget.error());
    const auto verified = coupling::detail::verify_checkpoint_execution_environment(
        *loaded, {.gram = &*gram}, images, limits.manifest.chunk, memory, stop);
    if (!verified)
        return std::unexpected(verified.error());
    if (const auto admitted = clock.admit(budget->execution_limit_ns()); !admitted)
        return std::unexpected(admitted.error());
    auto projection = coupling::detail::read_checkpoint_flat_projected_rhs(
        *loaded, input.state.system(), generation, limits.manifest.chunk, memory, stop);
    if (!projection)
        return std::unexpected(projection.error());
    if (const auto admitted = budget->enter_newton(clock.elapsed_ns(), stop); !admitted)
        return std::unexpected(admitted.error());
    return StandaloneFlatRhs{std::move(*projection), *budget, loaded->number};
}

core::Result<void> save_standalone_flat_rhs(
    const StandaloneFlatInput& input, const ResumeBudget& budget,
    const std::filesystem::path& parent, std::uint64_t number,
    const CaseCheckpointEnvelopeLimits& limits, io::detail::CheckpointRuntimeImageLimits images,
    io::detail::CheckpointPublicationLimits publication, const std::stop_token& stop) noexcept {
    namespace cp = io::detail;
    namespace flat = coupling::detail;
    using Code = core::FailureCode;
    constexpr auto operation = core::Operation::SaveCheckpoint;
    const auto fail = [](Code code) {
        return std::unexpected(core::Failure{code, core::Operation::SaveCheckpoint});
    };
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    const auto& launch = input.launch;
    const auto& clock = launch.prepared.clock;
    const auto& identity = launch.validated.identity;
    const auto& prepared = launch.prepared.source;
    const auto source = prepared.source_case();
    if (!source || !launch.memory || !clock.ready_for(identity, stop))
        return fail(Code::StaleGeneration);
    const auto chart = input.state.chart.chart().identity();
    const auto owner = input.state.chart.static_source();
    const auto current = source->get().identity();
    if (!owner || !current || !cp::same_identity(*owner, identity) ||
        !cp::same_identity(*current, identity) || !chart || *chart != input.state.system().chart())
        return fail(Code::StaleGeneration);
    const auto root = source->get().root();
    if (!root || root->restart || input.state.chart.patch_count() != 1)
        return fail(Code::InvalidInput);
    auto& plan = *launch.memory;
    if (plan.byte_limit() > root->resources.record().maximum_memory_bytes.unsigned_value())
        return fail(Code::ResourceExceeded);
    const auto patch = input.state.chart.patch(0);
    if (!patch)
        return fail(Code::InvalidInput);
    const auto gram = (*patch)->fixed_gram_execution();
    if (!gram)
        return fail(Code::InvalidInput);
    const auto policy = clock.resume_limits();
    const auto snapshot = budget.snapshot(clock.elapsed_ns(), stop);
    if (!snapshot)
        return fail(snapshot.error().code);
    if (!policy || snapshot->started_iterations != 1 ||
        snapshot->iteration_limit > policy->iterations || snapshot->wall_limit_ns > policy->wall_ns)
        return fail(Code::InvalidInput);
    const auto physical = coupling::detail::CaseFlatCheckpointGroups::prepare(
        prepared, input.state, plan, operation, stop);
    if (!physical)
        return std::unexpected(physical.error());
    const auto groups = physical->groups();
    const auto fingerprints = cp::frame_resume_checkpoint_fingerprints(
        prepared, groups, si_host_limits(stop), limits.fingerprints, plan, operation, stop);
    if (!fingerprints)
        return std::unexpected(fingerprints.error());
    const auto chunk = limits.manifest.chunk;
    const auto projected =
        flat::encode_checkpoint_flat_projected_rhs(input.state.system(), chunk, plan, stop);
    if (!projected)
        return std::unexpected(projected.error());
    const auto workers = cp::encode_checkpoint_pg_gram_execution(*gram, chunk, plan, stop);
    if (!workers)
        return std::unexpected(workers.error());
    const auto environment =
        flat::capture_checkpoint_process_environment(images, chunk, plan, stop);
    if (!environment)
        return std::unexpected(environment.error());
    const auto record = cp::encode_checkpoint_resume_budget(*snapshot, chunk, plan, stop);
    if (!record)
        return std::unexpected(record.error());
    const std::array chunks{
        cp::NamedCheckpointChunk{cp::checkpoint_build_record_name, environment->build},
        cp::NamedCheckpointChunk{cp::checkpoint_runtime_images_name, environment->images},
        cp::NamedCheckpointChunk{cp::checkpoint_thread_controls_name, environment->caller},
        cp::NamedCheckpointChunk{cp::checkpoint_pg_gram_execution_name, *workers},
        cp::NamedCheckpointChunk{flat::checkpoint_flat_projected_rhs_high_name, projected->high},
        cp::NamedCheckpointChunk{flat::checkpoint_flat_projected_rhs_low_name, projected->low},
        cp::NamedCheckpointChunk{cp::checkpoint_resume_budget_name, *record}};
    static_assert(chunks.size() == standalone_chunks);
    if (const auto admitted = clock.admit(budget.execution_limit_ns()); !admitted)
        return fail(admitted.error().code);
    const auto deadline = clock.publication_deadline(budget.execution_limit_ns());
    publication.maximum_total_bytes =
        std::min(publication.maximum_total_bytes,
                 root->resources.record().checkpoint_temporary_bytes.unsigned_value());
    return cp::save_checkpoint_directory(parent, number, chunks, *fingerprints, limits.manifest,
                                         publication, plan, stop, nullptr, &deadline);
}

namespace {
struct InitialFlatSystem {
    coupling::detail::CasePgFlatReplayState state;
    ResumeBudget budget;
};

core::Result<InitialFlatSystem> initial_system(const StaticCaseView& run,
                                               coupling::detail::CasePgFlatReplay& owner,
                                               core::Operation operation,
                                               const std::stop_token& stop) noexcept {
    namespace flat = coupling::detail;
    const auto& clock = run.prepared.clock;
    if (stop.stop_requested())
        return std::unexpected(core::Failure{core::FailureCode::Cancelled, operation});
    if (!run.memory || !clock.ready_for(run.validated.identity, stop))
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    const auto policy = clock.resume_limits();
    if (!policy)
        return std::unexpected(policy.error());
    const auto exhausted = [operation](core::ResourceKind kind, std::uint64_t required,
                                       std::uint64_t admitted) {
        core::FailureDetails details;
        details.resources.emplace(kind, required, admitted);
        return std::unexpected(
            core::Failure{core::FailureCode::ResourceExceeded, operation, details});
    };
    if (policy->iterations == 0)
        return exhausted(core::ResourceKind::Iterations, 1, policy->iterations);
    if (operation == core::Operation::SaveCheckpoint) {
        // Reject provably impossible saves before the expensive primary-rule preparation.
        // The complete manifest and all chunk sizes are still checked at publication.
        const auto input = run.validated.input.view();
        if (!input)
            return std::unexpected(input.error());
        const auto schema = input->schema.root();
        if (!schema)
            return std::unexpected(schema.error());
        const auto available =
            schema->resources.record().checkpoint_temporary_bytes.unsigned_value();
        if (available < io::detail::checkpoint_resume_budget_bytes)
            return exhausted(core::ResourceKind::Bytes, io::detail::checkpoint_resume_budget_bytes,
                             available);
    }
    auto budget = ResumeBudget::restore({policy->wall_ns, 0, policy->iterations, 0}, {0, false},
                                        *policy, clock.elapsed_ns(), stop);
    if (!budget)
        return std::unexpected(budget.error());
    struct Initial {
        ResumeBudget& budget;
        const StaticCaseRecoveryClock& clock;
        const std::stop_token& stop;
    } initial{*budget, clock, stop};
    const flat::CasePgFlatReplayBoundary boundary{
        &initial, [](void* pointer) noexcept {
            const auto& access = *static_cast<Initial*>(pointer);
            return access.budget.enter_newton(access.clock.elapsed_ns(), access.stop);
        }};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto state =
        prepare_flat_replay(owner, run.prepared.source, core::NumericalGeneration{1}, workspace,
                            *run.memory, stop, &boundary, &run.validated.references);
    if (!state)
        return std::unexpected(state.error());

    return InitialFlatSystem{std::move(*state), *budget};
}

struct Accounting {
    const StaticCaseRecoveryClock& clock;
    std::uint64_t ceiling;
    const std::stop_token& stop;
    ResumeBudget& budget;
};

core::Result<ResumedFlatEquilibrium>
solve_initial_system(const StaticCaseView& run, coupling::detail::CasePgFlatReplay& replay,
                     coupling::detail::CasePgFlatReplayState&& state, ResumeBudget& budget,
                     coupling::detail::CasePgFlatSystemOrigin origin, std::uint64_t number,
                     const std::stop_token& stop) noexcept {
    namespace flat = coupling::detail;
    const auto& clock = run.prepared.clock;
    auto& plan = *run.memory;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    Accounting account{clock, budget.execution_limit_ns(), stop, budget};
    const flat::CasePgFlatReplayAdmission admission{
        &account, [](void* pointer, bool next) noexcept -> core::Result<void> {
            const auto& charge = *static_cast<Accounting*>(pointer);
            if (next)
                return charge.budget.enter_newton(charge.clock.elapsed_ns(), charge.stop);
            return charge.clock.admit(charge.ceiling);
        }};
    auto solution = replay.solve(run.prepared.source, std::move(state),
                                 flat_replay_equilibrium_limits(plan, stop), origin, admission,
                                 workspace, plan);
    if (!solution)
        return std::unexpected(solution.error());
    if (const auto* rejected = std::get_if<flat::CasePgFlatEquilibriumUnconverged>(&*solution))
        return std::unexpected(rejected->failure);
    const auto consumed = budget.snapshot(clock.elapsed_ns(), stop);
    if (!consumed)
        return std::unexpected(consumed.error());
    return ResumedFlatEquilibrium{
        std::get<flat::CasePgFlatEquilibriumAccepted>(std::move(*solution)), *consumed, number};
}

} // namespace

core::Result<ResumedFlatEquilibrium>
run_flat_equilibrium(const StaticCaseView& run, coupling::detail::CasePgFlatReplay& replay,
                     const std::stop_token& stop) noexcept {
    auto initial = initial_system(run, replay, core::Operation::LinearizeEquilibrium, stop);
    if (!initial)
        return std::unexpected(initial.error());
    return solve_initial_system(run, replay, std::move(initial->state), initial->budget,
                                coupling::detail::CasePgFlatSystemOrigin::Initial, 0, stop);
}

core::Result<void> save_initial_flat_rhs(const StaticCaseRecoveryLaunch& run,
                                         coupling::detail::CasePgFlatReplay& owner,
                                         const std::filesystem::path& parent, std::uint64_t number,
                                         const CaseCheckpointEnvelopeLimits& limits,
                                         const std::stop_token& stop) noexcept {
    auto initial = initial_system(run.view(), owner, core::Operation::SaveCheckpoint, stop);
    if (!initial)
        return std::unexpected(initial.error());
    const auto& manifest = limits.manifest;
    return save_standalone_flat_rhs({run.view(), initial->state}, initial->budget, parent, number,
                                    limits, {512, 512ULL * 1024 * 1024},
                                    {manifest.maximum_chunks, manifest.chunk.maximum_payload_bytes,
                                     manifest.maximum_total_payload_bytes},
                                    stop);
}

core::Result<ResumedFlatEquilibrium>
resume_flat_equilibrium(const StaticCaseView& run, PendingFlatRhs&& pending,
                        const CaseCheckpointEnvelopeLimits& limits,
                        coupling::detail::CasePgFlatReplay& replay, const std::stop_token& stop,
                        bool* authenticated) noexcept {
    if (authenticated)
        *authenticated = false;
    namespace flat = coupling::detail;
    using Code = core::FailureCode;
    constexpr auto operation = core::Operation::Recover;
    const auto& clock = run.prepared.clock;
    if (!run.memory || !clock.ready_for(run.validated.identity, stop))
        return std::unexpected(core::Failure{Code::StaleGeneration, operation});
    if (const auto checked = clock.admit(pending.execution_limit_ns); !checked)
        return std::unexpected(checked.error());
    struct Readmission {
        const StaticCaseRecoveryClock& clock;
        std::uint64_t ceiling;
    } account{clock, pending.execution_limit_ns};
    const flat::CasePgFlatReplayBoundary boundary{&account, [](void* pointer) noexcept {
                                                      const auto& charge =
                                                          *static_cast<Readmission*>(pointer);
                                                      return charge.clock.admit(charge.ceiling);
                                                  }};
    const auto& source = run.prepared.source;
    auto& plan = *run.memory;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto state = prepare_flat_replay(replay, source, core::NumericalGeneration{1}, workspace, plan,
                                     stop, &boundary, &run.validated.references);
    if (!state)
        return std::unexpected(state.error());
    constexpr io::detail::CheckpointRuntimeImageLimits images{512, 512ULL * 1024 * 1024};
    auto restored = recover_standalone_flat_rhs({run, *state}, std::move(pending),
                                                core::NumericalGeneration{2}, limits, images, stop);
    if (!restored)
        return std::unexpected(restored.error());
    if (const auto bound = state->restore_rhs(std::move(restored->projection), stop); !bound)
        return std::unexpected(bound.error());
    if (authenticated)
        *authenticated = true;
    return solve_initial_system(run, replay, std::move(*state), restored->budget,
                                flat::CasePgFlatSystemOrigin::Restored, restored->checkpoint_number,
                                stop);
}
} // namespace uvlas::app
