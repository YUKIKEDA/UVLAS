#include "standalone_resume.hpp"

#include "checkpoint_directory_name.hpp"
#if defined(_WIN32) || defined(__linux__)
#include "coupling/case_pg_flat_observation_csv.hpp"
#include "flat_replay_profile.hpp"
#include "inspect_result.hpp"
#include "recover_flat_rhs.hpp"
#include "result_publication.hpp"

#include <uvlas/core/floating_point_environment.hpp>
#endif
#include "si_case_file.hpp"
#include "si_host_limits.hpp"

#include <algorithm>
#include <iostream>

namespace uvlas::app {
#if defined(_WIN32) || defined(__linux__)
// Stable storage: the patch borrows its chart; neither is moved once checked.
class PreparedStaticCase final {
public:
    explicit PreparedStaticCase(PreparedStaticInputs&& input) noexcept : inputs(std::move(input)) {}
    [[nodiscard]] StaticCaseView initial() const noexcept {
        return inputs.stored_.view();
    }
    PreparedStaticInputs inputs;
    const core::FloatingPointEnvironment controls = core::current_floating_point_environment();
    StaticReference reference;
};
#endif
namespace {
constexpr auto operation = core::Operation::Recover;
using core::FailureCode;

std::unexpected<CaseValidationFailure> reject(FailureCode code, std::string_view stage) noexcept {
    return std::unexpected(CaseValidationFailure{{code, operation}, stage, {}, {}});
}
using End = io::detail::FailedResultExit;
End failure_exit(FailureCode code) noexcept {
    switch (code) {
    case FailureCode::GeometryInvalid:
    case FailureCode::RankUnresolved:
    case FailureCode::ChartSingular:
        return End::Geometry;
    case FailureCode::PrecisionUnresolved:
    case FailureCode::Nonfinite:
    case FailureCode::FactorizationFailed:
    case FailureCode::LinearUnconverged:
    case FailureCode::NonlinearUnconverged:
    case FailureCode::EigenCoverageUnresolved:
        return End::Numerical;
    case FailureCode::ResourceExceeded:
        return End::Resources;
    case FailureCode::Cancelled:
        return End::Interrupted;
    case FailureCode::CheckpointCorrupt:
    case FailureCode::CheckpointIncompatible:
    case FailureCode::StaleGeneration:
        return End::Persistence;
    default:
        return End::Input;
    }
}

#if defined(_WIN32) || defined(__linux__)
using Report = std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>;

core::Result<std::filesystem::path> destination_path(std::string_view raw, core::ResourcePlan& plan,
                                                     const std::stop_token& stop) noexcept {
    return core::guard_entry(
        core::Operation::WriteResults, FailureCode::InvalidInput, {},
        [&]() -> core::Result<std::filesystem::path> {
            const auto clean = io::detail::normalize_reference_path(
                raw, {si_host_path_bytes, si_host_path_bytes, 128}, plan, stop, nullptr);
            if (!clean)
                return std::unexpected(clean.error());
            const auto normalized = clean->text();
            return std::filesystem::path{std::u8string_view{
                reinterpret_cast<const char8_t*>(normalized.data()), normalized.size()}};
        });
}

CaseCheckpointEnvelopeLimits checkpoint_limits() noexcept {
    return {{11, si_host_bytes},
            {{case_manifest_max_bytes,
              case_manifest_max_depth,
              case_manifest_max_nodes,
              case_manifest_max_nodes,
              case_manifest_max_string_bytes,
              case_manifest_max_number_bytes,
              case_manifest_max_bytes,
              {io::ParserAllocationMode::EstimateAdmission, si_host_bytes}},
             {4, case_manifest_max_bytes},
             8,
             si_host_bytes},
            {{si_host_path_bytes, si_host_path_bytes, 128},
             {{case_manifest_max_bytes, case_manifest_max_bytes + 1, 4096, case_manifest_max_bytes},
              16}}};
}

struct StaticPaths {
    std::filesystem::path original;
    std::filesystem::path requirements;
    std::optional<std::filesystem::path> checkpoint;
};

std::expected<StaticPaths, CaseValidationFailure>
static_paths(const std::filesystem::path& original, const std::filesystem::path& requirements,
             const std::filesystem::path* checkpoint, const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return reject(FailureCode::Cancelled, "cancelled");
    try {
        // Python releases the GIL during preparation. Bind every host path to one
        // working directory before the first file access, including the output parent.
        const auto cwd = (checkpoint && checkpoint->is_relative()) ||
                                 (!original.empty() && original.is_relative()) ||
                                 requirements.is_relative()
                             ? std::filesystem::current_path()
                             : std::filesystem::path{};
        const auto anchor = [&](const std::filesystem::path& path) {
            return path.empty() || path.is_absolute() ? path : cwd / path;
        };
        return StaticPaths{anchor(original), anchor(requirements),
                           checkpoint ? std::optional{anchor(*checkpoint)} : std::nullopt};
    } catch (const std::bad_alloc&) {
        return reject(FailureCode::ResourceExceeded, "host paths");
    } catch (...) {
        return reject(FailureCode::InvalidInput, "host paths");
    }
}

std::expected<StandaloneStaticLaunch, CaseValidationFailure>
prepare_files(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
              const std::filesystem::path& requirements, const std::stop_token& stop) noexcept {
    auto files = static_paths(original, requirements, &checkpoint, stop);
    if (!files)
        return std::unexpected(std::move(files.error()));
    const auto si = si_host_limits(stop);
    const structure::PgReferenceLimits wall{si.exact(), si_host_bytes, si_host_bytes, stop};
    if (!files->checkpoint)
        return reject(FailureCode::InvalidInput, "missing checkpoint directory");
    auto receiving = prepare_standalone_static_case(*files->checkpoint, files->original,
                                                    files->requirements, {}, wall);
    if (!receiving)
        return std::unexpected(std::move(receiving.error()));
    return receiving;
}

std::expected<std::filesystem::path, CaseValidationFailure>
static_destination(const ValidatedCase& input, core::ResourcePlan& memory,
                   const std::stop_token& stop) noexcept {
    const auto root = input.input.view();
    if (!root)
        return reject(FailureCode::StaleGeneration, "Case source");
    const auto schema = root->schema.root();
    if (!schema)
        return reject(FailureCode::StaleGeneration, "Case root");
    const auto output = schema->output.record();
    const auto view = output.visualization.record();
    if (view.enabled.boolean() &&
        (view.every_steps.unsigned_value() != 1 || !view.reference_geometry.boolean() ||
         !view.current_geometry.boolean() || !view.layers.size() ||
         schema->model.record().shells.size() != 1 || schema->model.record().beams.size() != 0))
        return reject(FailureCode::Unsupported, "static output policy");
    if (output.overwrite.text() != "reject_existing" || output.resume.text() != "explicit_only" ||
        output.observations.record().every_steps.unsigned_value() != 1 ||
        !std::holds_alternative<io::schema::CheckpointOutputOff>(output.checkpoint.record()))
        return reject(FailureCode::Unsupported, "static output policy");
    auto destination = destination_path(output.directory.text(), memory, stop);
    if (!destination)
        return reject(destination.error().code, "output directory");
    return std::move(*destination);
}

std::expected<void, CaseValidationFailure>
check_preparation(const ValidatedCase& input, const StaticCaseRecoveryInput& prepared,
                  core::ResourcePlan& memory, const std::stop_token& stop,
                  StaticReference& reference) noexcept {
    if (auto dest = static_destination(input, memory, stop); !dest) {
        dest.error().failure.operation = core::Operation::PrepareModel;
        return std::unexpected(std::move(dest.error()));
    }
    const auto reject_stage = [](core::Failure failure, std::string_view stage) {
        failure.operation = core::Operation::PrepareModel;
        return std::unexpected(CaseValidationFailure{failure, stage, {}, {}});
    };
    const auto& clock = prepared.clock;
    if (auto ready = clock.admit(); !ready)
        return reject_stage(ready.error(), "preparation deadline");
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto checked = check_static_reference(reference, prepared.source, input.references,
                                                workspace, memory, stop);
    if (!checked) {
        const auto source = input.input.view();
        if (source) {
            const auto root = source->schema.root();
            if (root && root->model.record().beams.size())
                return reject_stage(checked.error(), "beam chain reference");
        }
        return reject_stage(checked.error(), "flat reference");
    }
    if (auto ready = clock.admit(); !ready)
        return reject_stage(ready.error(), "preparation deadline");
    return {};
}

std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure>
acquire_static_run(const std::filesystem::path& original, const std::filesystem::path& requirements,
                   const std::stop_token& stop, StaticCaseRecoveryHostLimits host = {}) noexcept {
    const auto fail = [](CaseValidationFailure&& error) {
        error.failure.operation = core::Operation::PrepareModel;
        return std::unexpected(std::move(error));
    };
    auto files = static_paths(original, requirements, nullptr, stop);
    if (!files)
        return fail(std::move(files.error()));
    auto input = validate_case_file(files->original, stop);
    if (!input)
        return fail(std::move(input.error()));
    const auto si = si_host_limits(stop);
    const structure::PgReferenceLimits wall{si.exact(), si_host_bytes, si_host_bytes, stop};
    auto run = prepare_validated_static_case(std::move(*input), files->requirements, host, wall);
    if (!run)
        return fail(std::move(run.error()));
    return run;
}

Report finish_static(const StaticCaseView& run, PendingFlatRhs* pending,
                     const CaseCheckpointEnvelopeLimits& limits, const std::stop_token& stop,
                     const std::atomic_flag* interrupt,
                     const StaticReference* retained = nullptr) noexcept {
    namespace cp = io::detail;
    namespace flat = coupling::detail;

    auto& memory = *run.memory;
    const auto& source = run.prepared.source;
    const auto acquired = run.validated.input.view();
    if (!acquired || !acquired->root)
        return reject(FailureCode::InvalidInput, "output root");
    auto destination = static_destination(run.validated, memory, stop);
    if (!destination)
        return std::unexpected(std::move(destination.error()));
    flat::CasePgFlatReplay replay;
    bool authenticated = false;
    const auto policy = run.prepared.clock.resume_limits();
    if (!policy)
        return reject(policy.error().code, "execution limits");
    const auto ceiling = pending ? pending->execution_limit_ns : policy->wall_ns;
    const auto failure = [](core::Failure value, std::string_view stage) {
        return std::unexpected(CaseValidationFailure{value, stage, {}, {}});
    };
    std::optional<cp::ReadRoot> checkpoint;
    if (pending) {
        checkpoint.emplace(pending->snapshot.take_root());
        if (const auto safe = cp::verify_resume_output_parent(*destination, *acquired->root,
                                                              *checkpoint, memory, stop);
            !safe)
            return failure(safe.error(), "result publication");
    }
    std::optional<core::Failure> error;
    std::optional<std::string_view> csv;
    std::optional<cp::VisualizationSeries> visualization;
    core::PlannedBuffer<char> encoded;
    const auto root = acquired->schema.root();
    if (!root)
        return failure(root.error(), "Case root");
    const bool beam = !pending && root->model.record().beams.size() != 0;
    const auto observe = [&](core::Result<core::PlannedBuffer<char>> observation) {
        if (!observation)
            error = observation.error();
        else if (observation->size() != 0) {
            encoded = std::move(*observation);
            csv.emplace(encoded.values().data(), encoded.size());
        }
    };
    if (beam) {
        if (!run.prepared.clock.ready_for(run.validated.identity, stop))
            return reject(FailureCode::StaleGeneration, "beam input");
        if (const auto admitted = run.prepared.clock.admit(); !admitted)
            return failure(admitted.error(), "beam deadline");
        observe(run_static_beam(source, run.validated.references, memory, stop, retained));
    } else {
        if (retained) {
            if (pending)
                return reject(FailureCode::InvalidInput, "prepared checkpoint");
            if (auto attached = replay.borrow_reference(retained->flat); !attached)
                return failure(attached.error(), "prepared reference");
        }
        auto solved = pending ? resume_flat_equilibrium(run, std::move(*pending), limits, replay,
                                                        stop, &authenticated)
                              : run_flat_equilibrium(run, replay, stop);
        if (!pending && !solved && solved.error().operation == core::Operation::Recover)
            solved.error().operation = core::Operation::LinearizeEquilibrium;
        // No result is emitted for a failed compatibility check.
        if (pending && !solved &&
            (!authenticated || solved.error().code == FailureCode::CheckpointIncompatible ||
             solved.error().code == FailureCode::CheckpointCorrupt ||
             solved.error().code == FailureCode::StaleGeneration))
            return failure(solved.error(), "checkpoint recovery");
        if (!solved)
            error = solved.error();
        else {
            const auto arithmetic = flat_replay_trial_limits(memory, stop).arithmetic;
            observe(flat::encode_flat_observations(source, solved->accepted,
                                                   solved->checkpoint_number, arithmetic, memory));
            if (!error && root->output.record().visualization.record().enabled.boolean()) {
                // In a common denominator, pushing the second PK stress forward
                // brings four factors of F, then division by J brings three.
                // Allow eight trial widths (one for coefficients and sums).
                // The exact kernel still checks every intermediate and byte limit.
                auto surface = arithmetic;
                surface.algebra.maximum_value_bits = 8ULL * 16'384;
                surface.algebra.maximum_work_bits = 4 * surface.algebra.maximum_value_bits;
                auto series = replay.visualize(source, solved->accepted, surface, memory);
                if (!series) {
                    error = series.error();
                    csv.reset();
                } else
                    visualization.emplace(std::move(*series));
            }
        }
    }
    if (stop.stop_requested() || (interrupt && interrupt->test(std::memory_order_relaxed)))
        return reject(FailureCode::Cancelled, beam ? "beam equilibrium" : "flat equilibrium");
    // The explicit checkpoint holds an in-flight RHS, not a committed core::AcceptedState.
    const auto status = error ? cp::ResultStatus::failed(*error, failure_exit(error->code))
                              : cp::ResultStatus::completed();
    if (!status)
        return failure(status.error(), "result status");
    auto bundle = cp::write_resolved_result_documents(
        source, *status, {case_manifest_max_nodes, resolved_case_max_bytes, 1ULL << 46U},
        case_manifest_max_bytes, memory, stop);
    if (!bundle)
        return failure(bundle.error(), "result documents");
    if (!error) {
        if (const auto admitted = run.prepared.clock.admit(ceiling); !admitted)
            return failure(admitted.error(), "result deadline");
    }
    const auto deadline = run.prepared.clock.publication_deadline(ceiling);
    if (const auto wrote = cp::publish_result_directory(
            *destination, *bundle, memory, stop, csv, error ? nullptr : &deadline, acquired->root,
            interrupt, checkpoint ? &*checkpoint : nullptr,
            visualization ? &*visualization : nullptr);
        !wrote)
        return failure(wrote.error(), "result publication");
    if (error)
        return failure(*error, beam ? "beam equilibrium" : "flat equilibrium");
    return std::move(*bundle);
}
#endif
} // namespace

std::expected<StandaloneResumeInput, CaseValidationFailure>
acquire_standalone_resume(const std::filesystem::path& checkpoint,
                          const std::filesystem::path& original,
                          const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return reject(FailureCode::Cancelled, "cancelled");
    try {
        const auto valid_path = [](const std::filesystem::path& path) {
            return !path.empty() && path.native().find(std::filesystem::path::value_type{}) ==
                                        std::filesystem::path::string_type::npos;
        };
        if (!valid_path(original) || !valid_path(checkpoint))
            return reject(FailureCode::InvalidInput, "expected two nonempty paths");
        const auto leaf = checkpoint.filename().u8string();
        const auto number = io::detail::parse_checkpoint_directory_name(
            {reinterpret_cast<const char*>(leaf.data()), leaf.size()});
        if (!number)
            return reject(FailureCode::InvalidInput, "expected checkpoint-<number>");
        auto input = validate_case_file(original, stop);
        if (!input) {
            input.error().failure.operation = operation;
            return std::unexpected(std::move(input.error()));
        }
        const auto view = input->input.view();
        if (!view)
            return reject(FailureCode::StaleGeneration, "Case identity");
        const auto root = view->schema.root();
        if (!root)
            return reject(FailureCode::StaleGeneration, "Case schema");
        if (root->restart)
            return reject(FailureCode::InvalidInput, "original Case must not declare /restart");
        return StandaloneResumeInput{std::move(*input), checkpoint, *number};
    } catch (const std::bad_alloc&) {
        return reject(FailureCode::ResourceExceeded, "Case acquisition");
    } catch (...) {
        return reject(FailureCode::InvalidInput, "Case acquisition");
    }
}

std::expected<io::SiCase, CaseValidationFailure>
convert_resume_case(const ValidatedCase& original, const std::filesystem::path& requirements,
                    core::ResourcePlan& memory, const std::stop_token& stop) noexcept {
    io::detail::SiDocumentDiagnostic document;
    io::SiDiagnostic numeric;
    auto converted =
        convert_case_with_requirements(original, requirements, memory, stop, document, numeric);
    if (!converted) {
        try {
            auto failure = converted.error();
            failure.operation = operation;
            std::string location;
            if (document.row)
                location = "/quantities/" + std::to_string(*document.row);
            if (!document.field.empty())
                location += "/" + std::string{document.field};
            if (document.pointer.size() != 0)
                location += " Case " +
                            std::string{document.pointer.values().data(), document.pointer.size()};
            else if (const auto path = numeric.path())
                location += " Case " + std::string{*path};
            return std::unexpected(CaseValidationFailure{failure, "SI requirements",
                                                         std::move(location), document.byte});
        } catch (...) {
            return reject(FailureCode::ResourceExceeded, "SI diagnostics");
        }
    }
    return std::move(*converted);
}

std::expected<void, CaseValidationFailure> save_initial_flat_case(
    const std::filesystem::path& checkpoint, const std::filesystem::path& original,
    const std::filesystem::path& requirements, const std::stop_token& stop) noexcept {
#if defined(_WIN32) || defined(__linux__)
    auto files = prepare_files(checkpoint, original, requirements, stop);
    if (!files) {
        auto error = std::move(files.error());
        error.failure.operation = core::Operation::PrepareModel;
        return std::unexpected(std::move(error));
    }
    auto& launch = *files;
    const auto fail = [](core::Failure failure) {
        failure.operation = core::Operation::SaveCheckpoint;
        return std::unexpected(CaseValidationFailure{failure, "initial flat checkpoint", {}, {}});
    };
    try {
        const auto parent = launch.checkpoint.parent_path();
        coupling::detail::CasePgFlatReplay replay;
        const auto saved = save_initial_flat_rhs(launch.launch, replay, parent, launch.number,
                                                 checkpoint_limits(), stop);
        if (!saved)
            return fail(saved.error());
        return {};
    } catch (const std::bad_alloc&) {
        return fail({FailureCode::ResourceExceeded, core::Operation::SaveCheckpoint});
    } catch (...) {
        return fail({FailureCode::InvalidInput, core::Operation::SaveCheckpoint});
    }
#else
    (void)checkpoint;
    (void)original;
    (void)requirements;
    (void)stop;
    return reject(FailureCode::Unsupported, "checkpoint platform");
#endif
}

#if defined(_WIN32) || defined(__linux__)
std::expected<PreparedStaticCaseHandle, CaseValidationFailure>
prepare_static_case(const std::filesystem::path& original,
                    const std::filesystem::path& requirements,
                    const std::stop_token& stop) noexcept {
    const auto fail = [](core::Failure failure, std::string_view stage) {
        failure.operation = core::Operation::PrepareModel;
        return std::unexpected(CaseValidationFailure{failure, stage, {}, {}});
    };
    if (!core::current_floating_point_environment().supports_error_free_arithmetic())
        return fail({FailureCode::PrecisionUnresolved, core::Operation::PrepareModel},
                    "floating point environment");
    auto run = acquire_static_run(original, requirements, stop);
    if (!run)
        return std::unexpected(std::move(run.error()));
    auto inputs = PreparedStaticInputs::retain(std::move(*run), si_host_limits(stop));
    if (!inputs)
        return fail(inputs.error(), "preparation inputs");
    try {
        auto owner = std::make_shared<PreparedStaticCase>(std::move(*inputs));
        const auto view = owner->initial();
        if (auto ready = check_preparation(view.validated, view.prepared, *view.memory, stop,
                                           owner->reference);
            !ready)
            return std::unexpected(std::move(ready.error()));
        return owner;
    } catch (const std::bad_alloc&) {
        return fail({FailureCode::ResourceExceeded, core::Operation::PrepareModel},
                    "preparation owner");
    } catch (...) {
        return fail({FailureCode::InvalidInput, core::Operation::PrepareModel},
                    "preparation owner");
    }
}
Report run_prepared_case(const PreparedStaticCaseHandle& owner,
                         const std::filesystem::path& original,
                         const std::filesystem::path& requirements,
                         const StaticCaseRecoveryHostLimits& host,
                         const std::stop_token& stop) noexcept {
    const auto fail = [](core::Failure failure, std::string_view stage) {
        failure.operation = core::Operation::PrepareModel;
        return std::unexpected(CaseValidationFailure{failure, stage, {}, {}});
    };
    constexpr auto op = core::Operation::PrepareModel;
    if (!owner)
        return fail({FailureCode::InvalidInput, op}, "preparation owner");
    if (stop.stop_requested())
        return fail({FailureCode::Cancelled, op}, "prepared execution");
    if (owner->controls != core::current_floating_point_environment())
        return fail({FailureCode::PrecisionUnresolved, op}, "floating point environment");
    // The plan tracks cumulative allocations, not live bytes. Reserve the entire
    // preparation charge conservatively before converting the current SI request.
    const auto& prior = *owner->initial().memory;
    auto limits = host;
    const auto cap =
        std::min(prior.byte_limit(), host.maximum_memory_bytes.value_or(prior.byte_limit()));
    if (prior.allocated_bytes() >= cap)
        return fail({FailureCode::ResourceExceeded, op}, "retained memory");
    limits.maximum_memory_bytes = cap - prior.allocated_bytes();
    auto run = acquire_static_run(original, requirements, stop, limits);
    if (!run)
        return std::unexpected(std::move(run.error()));
    if (auto match = owner->inputs.match(run->view(), si_host_limits(stop)); !match)
        return fail(match.error(), "prepared inputs");
    auto result =
        finish_static(run->view(), nullptr, checkpoint_limits(), stop, nullptr, &owner->reference);
    if (!result && result.error().failure.operation == core::Operation::Recover)
        result.error().failure.operation = op;
    return result;
}
#endif

std::expected<void, CaseValidationFailure>
check_static_case(const std::filesystem::path& original, const std::filesystem::path& requirements,
                  const std::stop_token& stop) noexcept {
#if defined(_WIN32) || defined(__linux__)
    auto files = acquire_static_run(original, requirements, stop);
    if (!files)
        return std::unexpected(std::move(files.error()));
    const auto& run = *files;
    StaticReference reference;
    return check_preparation(run.validated, run.prepared, *run.memory, stop, reference);
#else
    (void)original;
    (void)requirements;
    (void)stop;
    return std::unexpected(CaseValidationFailure{
        {FailureCode::Unsupported, core::Operation::PrepareModel}, "static platform", {}, {}});
#endif
}

#if defined(_WIN32) || defined(__linux__)
namespace {
std::expected<StaticCasePreparation, CaseValidationFailure>
prepare_owned(const ValidatedCase& input, const std::filesystem::path& requirements,
              const std::stop_token& stop) noexcept {
    auto files = static_paths({}, requirements, nullptr, stop);
    if (!files) {
        files.error().failure.operation = core::Operation::PrepareModel;
        return std::unexpected(std::move(files.error()));
    }
    const auto si = si_host_limits(stop);
    const structure::PgReferenceLimits wall{si.exact(), si_host_bytes, si_host_bytes, stop};
    auto run = prepare_static_input(input, files->requirements, {}, wall);
    if (!run) {
        run.error().failure.operation = core::Operation::PrepareModel;
        return std::unexpected(std::move(run.error()));
    }
    return run;
}
} // namespace
#endif

std::expected<void, CaseValidationFailure>
check_static_case(const ValidatedCase& input, const std::filesystem::path& requirements,
                  const std::stop_token& stop) noexcept {
#if defined(_WIN32) || defined(__linux__)
    auto run = prepare_owned(input, requirements, stop);
    if (!run)
        return std::unexpected(std::move(run.error()));
    // Only validate the relative directory and policy; no destination is published.
    StaticReference reference;
    return check_preparation(input, run->prepared, *run->memory, stop, reference);
#else
    (void)input;
    (void)requirements;
    (void)stop;
    return std::unexpected(CaseValidationFailure{
        {FailureCode::Unsupported, core::Operation::PrepareModel}, "static platform", {}, {}});
#endif
}

std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
run_case(const std::filesystem::path& original, const std::filesystem::path& requirements,
         const std::stop_token& stop, const std::atomic_flag* interrupt) noexcept {
#if defined(_WIN32) || defined(__linux__)
    auto files = acquire_static_run(original, requirements, stop);
    if (!files)
        return std::unexpected(std::move(files.error()));
    auto result = finish_static(files->view(), nullptr, checkpoint_limits(), stop, interrupt);
    if (!result && result.error().failure.operation == core::Operation::Recover)
        result.error().failure.operation = core::Operation::PrepareModel;
    return result;
#else
    (void)interrupt;
    (void)original;
    (void)requirements;
    (void)stop;
    return std::unexpected(CaseValidationFailure{
        {FailureCode::Unsupported, core::Operation::PrepareModel}, "static platform", {}, {}});
#endif
}

std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
run_case(const ValidatedCase& input, const std::filesystem::path& requirements,
         const std::stop_token& stop) noexcept {
#if defined(_WIN32) || defined(__linux__)
    auto run = prepare_owned(input, requirements, stop);
    if (!run)
        return std::unexpected(std::move(run.error()));
    auto result = finish_static({input, run->prepared, run->memory.get()}, nullptr,
                                checkpoint_limits(), stop, nullptr);
    if (!result && result.error().failure.operation == core::Operation::Recover)
        result.error().failure.operation = core::Operation::PrepareModel;
    return result;
#else
    (void)input;
    (void)requirements;
    (void)stop;
    return std::unexpected(CaseValidationFailure{
        {FailureCode::Unsupported, core::Operation::PrepareModel}, "static platform", {}, {}});
#endif
}

std::expected<io::detail::ResolvedResultDocuments, CaseValidationFailure>
resume_case(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
            const std::filesystem::path& requirements, const std::stop_token& stop,
            const std::atomic_flag* interrupt) noexcept {
#if defined(_WIN32) || defined(__linux__)
    auto files = prepare_files(checkpoint, original, requirements, stop);
    if (!files)
        return std::unexpected(std::move(files.error()));
    auto& receiving = *files;
    const auto envelope_limits = checkpoint_limits();
    auto pending = admit_standalone_flat_rhs(receiving.launch, receiving.checkpoint,
                                             io::SourceId{1}, envelope_limits, stop);
    if (!pending)
        return std::unexpected(
            CaseValidationFailure{pending.error(), "checkpoint admission", {}, {}});
    return finish_static(receiving.launch.view(), &*pending, envelope_limits, stop, interrupt);
#else
    (void)interrupt;
    (void)checkpoint;
    (void)original;
    (void)requirements;
    (void)stop;
    return reject(FailureCode::Unsupported, "checkpoint platform");
#endif
}

namespace {
template <class T>
int finish_command(std::string_view command,
                   const std::expected<T, CaseValidationFailure>& result) {
    if (result)
        return 0;
    const auto& error = result.error();
    if (error.failure.code == FailureCode::Cancelled) {
        std::cerr << command << ": interrupted at " << case_diagnostic(error) << '\n';
        return static_cast<int>(End::Interrupted);
    }
    std::cerr << command << ": " << case_diagnostic(error) << '\n';
    if (error.stage == "result publication" && error.failure.code != FailureCode::ResourceExceeded)
        return static_cast<int>(End::Persistence);
    return static_cast<int>(failure_exit(error.failure.code));
}

} // namespace

int prepare_static(const std::filesystem::path& original, const std::filesystem::path& requirements,
                   const std::stop_token& stop, const std::atomic_flag& interrupt) {
    const auto result = check_static_case(original, requirements, stop);
    if (result && (stop.stop_requested() || interrupt.test(std::memory_order_relaxed))) {
        std::cerr << "prepare: interrupted at completion\n";
        return static_cast<int>(End::Interrupted);
    }
    if (result)
        std::cout << "Case preparation succeeded.\n";
    return finish_command("prepare", result);
}

int run_static(const std::filesystem::path& original, const std::filesystem::path& requirements,
               const std::stop_token& stop, const std::atomic_flag* interrupt) {
    return finish_command("run", run_case(original, requirements, stop, interrupt));
}
int resume(const std::filesystem::path& checkpoint, const std::filesystem::path& original,
           const std::filesystem::path& requirements, const std::stop_token& stop,
           const std::atomic_flag* interrupt) {

    return finish_command("resume",
                          resume_case(checkpoint, original, requirements, stop, interrupt));
}
} // namespace uvlas::app
