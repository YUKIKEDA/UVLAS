#include "recover_static_case.hpp"

#include "io/checkpoint_si_requirements.hpp"
#include "io/schema_identity.hpp"
#include "si_host_limits.hpp"
#include "structure/pg_rank_storage.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <limits>
#include <utility>

namespace uvlas::app {
namespace {
using Clock = std::chrono::steady_clock;
namespace pg = structure::detail;
constexpr auto operation = core::Operation::Recover;

core::Failure recovery_failure(const core::Failure& failure) noexcept {
    return {failure.code, operation, failure.details};
}

core::Result<void> admit_case_memory(std::uint64_t capacity,
                                     const core::ResourcePlan& plan) noexcept {
    if (plan.byte_limit() <= capacity)
        return {};
    core::FailureDetails details;
    details.resources = core::ResourceUsage{core::ResourceKind::Bytes, plan.byte_limit(), capacity};
    return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded, operation, details});
}

// Compare acquired model files by their declaration slots, not paths or inode numbers.
// A sidecar authenticates its own child declarations. Observation references have a
// separate condition digest which also covers the receiving restart declaration.
core::Result<void> match_model_sources(const ValidatedCase& original, const ValidatedCase& current,
                                       const StaticCaseRecoveryClock& clock) noexcept {
    using Code = core::FailureCode;
    const auto stale = std::unexpected(core::Failure{Code::StaleGeneration, operation});
    const auto mismatch = std::unexpected(core::Failure{Code::CheckpointIncompatible, operation});
    const auto identity = current.references.identity();
    if (!identity || !io::detail::same_identity(*identity, current.identity))
        return stale;
    using Edge = io::detail::ReferenceGraphEdgeView;
    const auto next = [&](const ValidatedCase& input,
                          core::Index& cursor) -> core::Result<std::optional<Edge>> {
        const auto count = input.references.dependency_count({});
        if (!count)
            return stale;
        while (cursor < *count) {
            if (const auto admitted = clock.admit(); !admitted)
                return std::unexpected(admitted.error());
            const auto edge = input.references.dependency({}, cursor++);
            if (!edge)
                return stale;
            if (edge->declaration_pointer.starts_with("/model/"))
                return *edge;
        }
        return std::nullopt;
    };
    core::Index saved_index = 0;
    core::Index receiving_index = 0;
    for (;;) {
        const auto saved = next(original, saved_index);
        if (!saved)
            return std::unexpected(saved.error());
        const auto receiving = next(current, receiving_index);
        if (!receiving)
            return std::unexpected(receiving.error());
        if (saved->has_value() != receiving->has_value())
            return mismatch;
        if (!*saved)
            return {};
        const auto& left = **saved;
        const auto& right = **receiving;
        if (left.declaration_pointer != right.declaration_pointer ||
            left.topology.role != right.topology.role)
            return mismatch;
        const auto before = original.references.snapshot(left.topology.dependency);
        const auto after = current.references.snapshot(right.topology.dependency);
        if (!before || !after)
            return stale;
        const auto& a = before->get();
        const auto& b = after->get();
        const auto first = a.file.view();
        const auto second = b.file.view();
        if (!first || !second)
            return stale;
        if (a.location.source != b.location.source ||
            a.declaring_mesh_geometry != b.declaring_mesh_geometry ||
            first->bytes.size() != second->bytes.size() || first->digest != second->digest)
            return mismatch;
    }
}

} // namespace

namespace {
constexpr auto preparing = core::Operation::PrepareModel;
auto stale_inputs() noexcept {
    return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, preparing});
}

std::unexpected<core::Failure> preparation_failure(const core::Failure& error) noexcept {
    return std::unexpected(core::Failure{error.code, preparing, error.details});
}

core::Result<void> check_owners(StaticCaseView run, const std::stop_token& stop) noexcept {
    const auto& clock = run.prepared.clock;
    if (stop.stop_requested())
        return std::unexpected(core::Failure{core::FailureCode::Cancelled, preparing});
    if (auto ready = clock.admit(); !ready)
        return preparation_failure(ready.error());
    const auto& identity = run.validated.identity;
    const auto input = run.validated.input.view();
    const auto refs = run.validated.references.identity();
    const auto converted = run.prepared.source.source_case();
    if (!run.memory || !input || !refs || !converted || !clock.ready_for(identity, stop) ||
        !io::detail::same_identity(identity, *refs))
        return stale_inputs();
    const auto raw_id = input->schema.identity();
    const auto si_id = converted->get().identity();
    if (!raw_id || !si_id || !io::detail::same_identity(identity, *raw_id) ||
        !io::detail::same_identity(identity, *si_id))
        return stale_inputs();
    const auto root = input->schema.root();
    if (!root || root->restart)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, preparing});
    return {};
}

// Reuse the existing sorted JSON Pointer and reduced-rational encoding. The
// precision group has no model-specific records here. Nothing is serialized to disk.
core::Result<io::SourceDigest> preparation_precision(StaticCaseView run,
                                                     const io::SiLimits& limits) noexcept {
    namespace cp = io::detail;
    std::array<cp::CheckpointFingerprintGroup, cp::checkpoint_fingerprint_members.size()> groups{};
    for (auto& group : groups)
        group.encoding_version = 1;
    // The framer contributes analysis.kind, container.schema, resume.budget and SI rows.
    const auto keys = cp::frame_resume_checkpoint_fingerprints(run.prepared.source, groups, limits,
                                                               {4, si_host_bytes}, *run.memory,
                                                               preparing, limits.stop());
    if (auto ready = run.prepared.clock.admit(); !ready)
        return preparation_failure(ready.error());
    if (!keys)
        return preparation_failure(keys.error());
    return keys->precision;
}
} // namespace

core::Result<void> match_prepared_references(const io::detail::ReferencedCase& first,
                                             const io::detail::ReferencedCase& next,
                                             const StaticCaseRecoveryClock& clock) noexcept {
    if (auto ready = clock.admit(); !ready)
        return preparation_failure(ready.error());
    const auto edges = [&](std::optional<core::Index> parent) -> core::Result<void> {
        const auto n = first.dependency_count(parent);
        const auto m = next.dependency_count(parent);
        if (!n || !m || *n != *m)
            return stale_inputs();
        for (core::Index i = 0; i < *n; ++i) {
            if (auto ready = clock.admit(); !ready)
                return preparation_failure(ready.error());
            const auto a = first.dependency(parent, i);
            const auto b = next.dependency(parent, i);
            if (!a || !b || a->original_path != b->original_path ||
                a->declaration_pointer != b->declaration_pointer ||
                a->topology.consumer != b->topology.consumer ||
                a->topology.dependency != b->topology.dependency ||
                a->topology.declaring_source != b->topology.declaring_source ||
                a->topology.role != b->topology.role ||
                a->topology.declaration_node != b->topology.declaration_node)
                return stale_inputs();
        }
        return {};
    };
    const auto left_order = first.dependency_first();
    const auto right_order = next.dependency_first();
    if (!first.identity() || !next.identity() || left_order.size() != right_order.size())
        return stale_inputs();
    if (auto root = edges({}); !root)
        return root;
    for (std::size_t rank = 0; rank < left_order.size(); ++rank) {
        const auto i = left_order[rank];
        if (i != right_order[rank])
            return stale_inputs();
        if (auto ready = clock.admit(); !ready)
            return preparation_failure(ready.error());
        const auto before = first.snapshot(i);
        const auto after = next.snapshot(i);
        const auto from = first.normalized_path(i);
        const auto to = next.normalized_path(i);
        if (!before || !after || !from || !to || *from != *to)
            return stale_inputs();
        const auto& a = before->get();
        const auto& b = after->get();
        const auto left = a.file.view();
        const auto right = b.file.view();
        if (!left || !right || left->digest != right->digest ||
            left->bytes.size() != right->bytes.size() || a.pointer() != b.pointer() ||
            a.location.source != b.location.source || a.location.role != b.location.role ||
            a.location.declaring_file != b.location.declaring_file ||
            a.location.declaration_node != b.location.declaration_node ||
            a.declaring_mesh_geometry != b.declaring_mesh_geometry)
            return stale_inputs();
        if (auto matched = edges(i); !matched)
            return matched;
    }
    return {};
}

core::Result<PreparedStaticInputs>
PreparedStaticInputs::retain(StaticCaseRecoveryLaunch&& run, const io::SiLimits& limits) noexcept {
    if (auto valid = check_owners(run.view(), limits.stop()); !valid)
        return std::unexpected(valid.error());
    auto precision = preparation_precision(run.view(), limits);
    if (!precision)
        return std::unexpected(precision.error());
    return PreparedStaticInputs{std::move(run), *precision};
}

core::Result<void> PreparedStaticInputs::match(StaticCaseView run,
                                               const io::SiLimits& limits) const noexcept {
    if (auto valid = check_owners(run, limits.stop()); !valid)
        return valid;
    if (!stored_.memory ||
        !io::detail::same_identity(stored_.validated.identity, run.validated.identity))
        return stale_inputs();
    if (auto files = match_prepared_references(stored_.validated.references,
                                               run.validated.references, run.prepared.clock);
        !files)
        return files;
    auto precision = preparation_precision(run, limits);
    if (!precision)
        return std::unexpected(precision.error());
    if (*precision != precision_)
        return stale_inputs();
    return {};
}

StaticCaseRecoveryClock::StaticCaseRecoveryClock(const ValidatedCase& input,
                                                 std::optional<std::uint64_t> host_cap,
                                                 std::stop_token stop) noexcept
    : started_{Clock::now()},
      identity_{input.identity},
      stop_{std::move(stop)},
      initial_host_cap_{host_cap} {}

core::Result<void>
StaticCaseRecoveryClock::admit(std::optional<std::uint64_t> host_cap) const noexcept {
    if (stop_.stop_requested())
        return std::unexpected(core::Failure{core::FailureCode::Cancelled, operation});
    constexpr auto unlimited = std::numeric_limits<std::uint64_t>::max();
    const auto cap = std::min(bound_cap_.value_or(initial_host_cap_.value_or(unlimited)),
                              host_cap.value_or(unlimited));
    const auto elapsed_nanoseconds = elapsed_ns();
    if (elapsed_nanoseconds >= cap) {
        core::FailureDetails details;
        details.resources =
            core::ResourceUsage{core::ResourceKind::Nanoseconds, elapsed_nanoseconds, cap};
        return std::unexpected(
            core::Failure{core::FailureCode::ResourceExceeded, operation, details});
    }
    return {};
}

std::uint64_t StaticCaseRecoveryClock::elapsed_ns() const noexcept {
    const auto elapsed =
        std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - started_).count();
    return static_cast<std::uint64_t>(std::max(elapsed, decltype(elapsed){0}));
}

core::Result<ResumeLimits> StaticCaseRecoveryClock::resume_limits() const noexcept {
    if (!case_limits_)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    return *case_limits_;
}

core::Result<void> StaticCaseRecoveryClock::bind(const io::SiCase& source,
                                                 const structure::PgReferenceLimits& limits,
                                                 core::ResourcePlan& plan) noexcept {
    if (const auto admitted = admit(); !admitted)
        return admitted;
    const auto schema = source.source_case();
    if (!schema)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    const auto identity = schema->get().identity();
    if (bound_cap_ || !identity || !io::detail::same_identity(identity_, *identity) ||
        stop_ != limits.cancellation)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    const auto root = schema->get().root();
    if (!root)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    const auto cap = case_wall_nanoseconds(source, limits, {}, plan);
    if (!cap)
        return std::unexpected(cap.error());
    if (const auto admitted = admit(*cap); !admitted)
        return admitted;
    bound_cap_ = std::min(*cap, initial_host_cap_.value_or(*cap));
    case_limits_ =
        ResumeLimits{*cap, root->resources.record().maximum_total_iterations.unsigned_value(),
                     initial_host_cap_};
    return {};
}

bool StaticCaseRecoveryClock::ready_for(const io::SchemaIdentity& identity,
                                        const std::stop_token& stop) const noexcept {
    return bound_cap_.has_value() && io::detail::same_identity(identity_, identity) &&
           stop_ == stop;
}

core::Result<std::uint64_t> case_wall_nanoseconds(const io::SiCase& source,
                                                  const structure::PgReferenceLimits& limits,
                                                  std::optional<std::uint64_t> host_cap,
                                                  core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {}, [&]() -> core::Result<std::uint64_t> {
            try {
                pg::ReferenceArithmetic math{limits, plan};
                math.admit(4);
                const auto& schema = pg::partition_take(source.source_case()).get();
                const auto resources = pg::partition_take(schema.root()).resources.record();
                const auto recipe =
                    pg::partition_take(source.quantity(resources.maximum_wall_seconds)).recipe;
                constexpr io::SchemaDimension time{{0, 0, 1, 0}};
                if (recipe.pi_power != 0 || recipe.dimensions.exponents != time.exponents)
                    pg::partition_fail(core::FailureCode::InvalidInput);
                const auto seconds =
                    pg::partition_take(io::materialize_rational(recipe, math.leaf_limits, plan));
                if (seconds.sign() <= 0)
                    pg::partition_fail(core::FailureCode::InvalidInput);

                // Round down to the clock diagnostic unit so conversion cannot extend the budget.
                const auto scaled = math.mul(seconds, math.constant("1000000000"));
                const auto& ratio = pg::ExactFactory::value(scaled).backend();
                math.charge(pg::partition_mul(ratio.num().size(), ratio.denom().size()));
                const pg::Integer nanoseconds = pg::rank_copy_integer<pg::Integer>(ratio.num()) /
                                                pg::rank_copy_integer<pg::Integer>(ratio.denom());
                constexpr auto maximum = std::numeric_limits<std::uint64_t>::max();
                const auto cap =
                    nanoseconds > maximum ? maximum : nanoseconds.convert_to<std::uint64_t>();
                return std::min(cap, host_cap.value_or(cap));
            } catch (const pg::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<StaticCaseRecoveryInput> prepare_static_case_recovery_input(
    const ValidatedCase& input, StaticCaseSiRequirements requirements,
    const io::SiLimits& si_limits, const structure::PgReferenceLimits& work,
    std::optional<std::uint64_t> host_wall_nanoseconds, core::ResourcePlan& plan,
    io::SiDiagnostic* diagnostic) noexcept {
    StaticCaseRecoveryClock clock{input, host_wall_nanoseconds, work.cancellation};
    if (diagnostic)
        diagnostic->reset();
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (!requirements || si_limits.stop() != work.cancellation)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});

    const auto source = input.input.view();
    if (!source)
        return std::unexpected(recovery_failure(source.error()));
    const auto identity = source->schema.identity();
    const auto root = source->schema.root();
    if (!identity || !root || !io::detail::same_identity(*identity, input.identity))
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation});
    const auto analysis = root->analysis.record();
    const auto* statics = std::get_if<io::schema::AnalysisStatic>(&analysis);
    if (!statics ||
        statics->physics.selected() != decltype(statics->physics.selected())::ItemStructural ||
        !std::holds_alternative<io::schema::ContinuationFixed>(
            statics->branch.record().continuation.record()))
        return std::unexpected(core::Failure{core::FailureCode::Unsupported, operation});
    const auto capacity = root->resources.record().maximum_memory_bytes.unsigned_value();
    if (const auto admitted = admit_case_memory(capacity, plan); !admitted)
        return std::unexpected(admitted.error());

    const auto within_wall = [&]() {
        auto admitted = clock.admit();
        if (!admitted && diagnostic)
            diagnostic->reset();
        return admitted;
    };
    const auto catalog = io::make_si_catalog(source->schema, si_limits, plan, diagnostic);
    if (const auto admitted = within_wall(); !admitted)
        return std::unexpected(admitted.error());
    if (!catalog)
        return std::unexpected(recovery_failure(catalog.error()));
    const auto request = requirements(input, *catalog, si_limits, plan, diagnostic);
    if (const auto admitted = within_wall(); !admitted)
        return std::unexpected(admitted.error());
    if (!request)
        return std::unexpected(recovery_failure(request.error()));
    auto converted =
        io::convert_case_to_si(source->schema, *catalog, *request, si_limits, plan, diagnostic);
    if (const auto admitted = within_wall(); !admitted)
        return std::unexpected(admitted.error());
    if (!converted)
        return std::unexpected(recovery_failure(converted.error()));
    if (const auto bound = clock.bind(*converted, work, plan); !bound)
        return std::unexpected(bound.error());
    return StaticCaseRecoveryInput{std::move(*converted), std::move(clock)};
}

std::expected<VerifiedSavedStaticCase, ResultInspectionFailure>
prepare_saved_static_case(const ValidatedCase& original, const std::filesystem::path& directory,
                          StaticCaseSiRequirements requirements, const io::SiLimits& limits,
                          const structure::PgReferenceLimits& work,
                          io::detail::ResolvedCaseDocumentLimits output,
                          std::optional<std::uint64_t> host_wall_nanoseconds,
                          core::ResourcePlan& plan, io::SiDiagnostic* diagnostic) noexcept {
    const auto fail = [](const core::Failure& failure, std::string_view subject) {
        return std::unexpected(ResultInspectionFailure{recovery_failure(failure), subject});
    };
    if (diagnostic)
        diagnostic->reset();
    if (work.cancellation.stop_requested())
        return fail({core::FailureCode::Cancelled, operation}, "saved Case");
    const auto references = original.references.identity();
    if (!references || !io::detail::same_identity(*references, original.identity))
        return fail({core::FailureCode::StaleGeneration, operation}, "Case references");
    auto prepared = prepare_static_case_recovery_input(original, requirements, limits, work,
                                                       host_wall_nanoseconds, plan, diagnostic);
    if (!prepared)
        return fail(prepared.error(), "saved Case");
    const auto files = read_verified_result_files(directory, plan, work.cancellation);
    if (const auto admitted = prepared->clock.admit(); !admitted)
        return fail(admitted.error(), "result metadata");
    if (!files)
        return fail(files.error().failure, files.error().subject);
    const auto& saved = files->identities;
    if (saved.original_case != original.identity.source)
        return fail({core::FailureCode::InvalidInput, operation}, "original_case");
    if (!saved.resolved_case)
        return fail({core::FailureCode::InvalidInput, operation}, "resolved_case_sha256");

    // Re-encode the complete ledger including exact requirements, dimensions,
    // retained low words and the source itself, never using the saved values as inputs.
    auto replay =
        io::detail::write_resolved_case_document(prepared->source, output, plan, work.cancellation);
    if (const auto admitted = prepared->clock.admit(); !admitted)
        return fail(admitted.error(), "resolved-case.json");
    if (!replay)
        return fail(replay.error(), "resolved-case.json");
    const auto regenerated = replay->provenance();
    if (!regenerated || regenerated->resolved_case != saved.resolved_case)
        return fail({core::FailureCode::InvalidInput, operation}, "resolved-case.json");
    return VerifiedSavedStaticCase{std::move(*prepared), std::move(*replay)};
}

std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure> prepare_static_case_recovery_launch(
    std::expected<ValidatedCase, CaseValidationFailure>&& validated,
    StaticCaseRecoveryHostLimits host, StaticCaseSiRequirements requirements,
    const io::SiLimits& si_limits, const structure::PgReferenceLimits& work,
    io::SiDiagnostic* diagnostic) noexcept {
    if (diagnostic)
        diagnostic->reset();
    const auto fail = [](core::Failure failure) {
        return std::unexpected(
            CaseValidationFailure{failure, "static recovery preparation", {}, {}});
    };
    if (work.cancellation.stop_requested())
        return fail({core::FailureCode::Cancelled, operation});

    try {
        if (!validated) {
            auto failure = std::move(validated.error());
            failure.failure = recovery_failure(failure.failure);
            return std::unexpected(std::move(failure));
        }

        const auto acquired = validated->input.view();
        if (!acquired)
            return fail(recovery_failure(acquired.error()));
        const auto root = acquired->schema.root();
        if (!root)
            return fail(recovery_failure(root.error()));
        if (!root->restart)
            return std::unexpected(
                CaseValidationFailure{{core::FailureCode::InvalidInput, operation},
                                      "checkpoint declaration",
                                      "/restart",
                                      {}});
        const auto case_capacity = root->resources.record().maximum_memory_bytes.unsigned_value();
        auto memory = std::make_unique<core::ResourcePlan>(
            std::min(case_capacity, host.maximum_memory_bytes.value_or(case_capacity)));
        auto prepared =
            prepare_static_case_recovery_input(*validated, requirements, si_limits, work,
                                               host.maximum_wall_nanoseconds, *memory, diagnostic);
        if (!prepared)
            return fail(prepared.error());
        return StaticCaseRecoveryLaunch{std::move(*validated), std::move(*prepared),
                                        std::move(memory)};
    } catch (const std::bad_alloc&) {
        return fail({core::FailureCode::ResourceExceeded, operation});
    } catch (...) {
        return fail({core::FailureCode::InvalidInput, operation});
    }
}

std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure> prepare_verified_static_case_replay(
    std::expected<ValidatedCase, CaseValidationFailure>&& validated,
    const SavedStaticCaseRequest& archive, StaticCaseRecoveryHostLimits host,
    StaticCaseSiRequirements requirements, const io::SiLimits& si_limits,
    const structure::PgReferenceLimits& work, io::SiDiagnostic* diagnostic) noexcept {
    auto launch = prepare_static_case_recovery_launch(std::move(validated), host, requirements,
                                                      si_limits, work, diagnostic);
    if (!launch)
        return launch;
    const auto fail = [](const core::Failure& failure, std::string_view stage) {
        return std::unexpected(CaseValidationFailure{recovery_failure(failure), stage, {}, {}});
    };
    const auto saved = prepare_saved_static_case(
        archive.original, archive.directory, archive.requirements, si_limits, work, archive.limits,
        host.maximum_wall_nanoseconds, *launch->memory, diagnostic);
    const auto& clock = launch->prepared.clock;
    if (const auto admitted = clock.admit(); !admitted)
        return fail(admitted.error(), "saved Case");
    if (!saved)
        return fail(saved.error().failure, saved.error().subject);
    if (const auto matched = match_model_sources(archive.original, launch->validated, clock);
        !matched)
        return fail(matched.error(), "saved model references");
    const auto current = io::detail::write_resolved_case_document(
        launch->prepared.source, archive.limits, *launch->memory, work.cancellation);
    if (const auto admitted = clock.admit(); !admitted)
        return fail(admitted.error(), "receiving Case");
    if (!current)
        return fail(current.error(), "receiving Case");
    auto left = saved->document.quantity_records();
    auto right = current->quantity_records();
    constexpr auto incompatible = core::FailureCode::CheckpointIncompatible;
    if (left.empty() || left.size() != right.size())
        return fail({incompatible, operation}, "saved SI quantities");
    while (!left.empty()) {
        if (const auto admitted = clock.admit(); !admitted)
            return fail(admitted.error(), "saved SI quantities");
        const auto count = std::min(left.size(), std::size_t{64} * 1024);
        if (left.substr(0, count) != right.substr(0, count))
            return fail({incompatible, operation}, "saved SI quantities");
        left.remove_prefix(count);
        right.remove_prefix(count);
    }
    if (const auto admitted = clock.admit(); !admitted)
        return fail(admitted.error(), "saved SI quantities");
    return launch;
}

std::expected<StandaloneStaticLaunch, CaseValidationFailure> prepare_standalone_static_case(
    const std::filesystem::path& checkpoint, const std::filesystem::path& original,
    const std::filesystem::path& requirements, StaticCaseRecoveryHostLimits host,
    const structure::PgReferenceLimits& work) noexcept {
    auto input = acquire_standalone_resume(checkpoint, original, work.cancellation);
    if (!input)
        return std::unexpected(std::move(input.error()));
    auto launch =
        prepare_validated_static_case(std::move(input->original), requirements, host, work);
    if (!launch)
        return std::unexpected(std::move(launch.error()));
    return StandaloneStaticLaunch{std::move(*launch), std::move(input->checkpoint), input->number};
}

std::expected<StaticCaseRecoveryLaunch, CaseValidationFailure>
prepare_validated_static_case(ValidatedCase&& original, const std::filesystem::path& requirements,
                              StaticCaseRecoveryHostLimits host,
                              const structure::PgReferenceLimits& work) noexcept {
    auto run = prepare_static_input(original, requirements, host, work);
    if (!run)
        return std::unexpected(std::move(run.error()));
    return StaticCaseRecoveryLaunch{std::move(original), std::move(run->prepared),
                                    std::move(run->memory)};
}

std::expected<StaticCasePreparation, CaseValidationFailure>
prepare_static_input(const ValidatedCase& original, const std::filesystem::path& requirements,
                     StaticCaseRecoveryHostLimits host,
                     const structure::PgReferenceLimits& work) noexcept {
    using Code = core::FailureCode;
    const auto fail = [](core::Failure failure) {
        return std::unexpected(
            CaseValidationFailure{recovery_failure(failure), "standalone preparation", {}, {}});
    };
    try {
        StaticCaseRecoveryClock clock{original, host.maximum_wall_nanoseconds, work.cancellation};
        if (const auto admitted = clock.admit(); !admitted)
            return fail(admitted.error());
        const auto acquired = original.input.view();
        if (!acquired)
            return fail(acquired.error());
        const auto root = acquired->schema.root();
        if (!root)
            return fail(root.error());
        if (root->restart)
            return fail({Code::InvalidInput, operation});
        const auto capacity = root->resources.record().maximum_memory_bytes.unsigned_value();
        auto memory = std::make_unique<core::ResourcePlan>(
            std::min(capacity, host.maximum_memory_bytes.value_or(capacity)));
        auto converted = convert_resume_case(original, requirements, *memory, work.cancellation);
        if (const auto admitted = clock.admit(); !admitted)
            return fail(admitted.error());
        if (!converted)
            return std::unexpected(std::move(converted.error()));
        const auto analysis = root->analysis.record();
        const auto* statics = std::get_if<io::schema::AnalysisStatic>(&analysis);
        if (!statics ||
            statics->physics.selected() != decltype(statics->physics.selected())::ItemStructural ||
            !std::holds_alternative<io::schema::ContinuationFixed>(
                statics->branch.record().continuation.record()))
            return fail({Code::Unsupported, operation});
        if (const auto bound = clock.bind(*converted, work, *memory); !bound)
            return fail(bound.error());
        return StaticCasePreparation{{std::move(*converted), std::move(clock)}, std::move(memory)};
    } catch (const std::bad_alloc&) {
        return fail({Code::ResourceExceeded, operation});
    } catch (...) {
        return fail({Code::InvalidInput, operation});
    }
}

} // namespace uvlas::app
