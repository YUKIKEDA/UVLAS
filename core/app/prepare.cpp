#include "app/prepare.hpp"

#include "app/catalog.hpp"
#include "app/flutter.hpp"
#include "app/flutter_archive.hpp"
#include "app/static_output.hpp"
#include "coupled/static_rank.hpp"
#include "io/external_detail.hpp"
#include "io/flutter_directory.hpp"
#include "io/flutter_extraction.hpp"
#include "io/flutter_fingerprints.hpp"
#include "io/flutter_mode.hpp"
#include "io/flutter_mode_chunk.hpp"
#include "io/flutter_normal.hpp"
#include "io/flutter_queue.hpp"
#include "io/flutter_queue_chunk.hpp"
#include "io/flutter_scan_chunk.hpp"
#include "io/flutter_search.hpp"
#include "io/flutter_track.hpp"
#include "io/prescribed_checkpoint.hpp"
#include "io/static_files.hpp"
#include "io/traction_execution.hpp"
#include "io/transport_policy.hpp"

#include <algorithm>
#include <cmath>
#include <map>

namespace uvlas::app {
namespace {
// Host work limits for the single clamped rectangular PG plate. Orders,
// physical scales and SI tolerances are supplied by the two input documents.
constexpr structure::PgTraceLimits trace{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
constexpr structure::PgTransformLimits gram{1'000'000'000, 200'000'000'000};
constexpr io::PlatePreparationLimits basis{{21, 933, 10000000, 1000000, 2000000000},
                                           {4, 4, 1000000000, 128, 4},
                                           {100, 1000, 1000, 10000, 1000000, 4096, 128},
                                           gram,
                                           gram,
                                           224,
                                           256,
                                           192,
                                           trace,
                                           {trace, 1, 1, 1024, 1024, 1000000},
                                           1000000,
                                           100000};
constexpr io::TokenLimits decimal{1024, 1024, 16, 1000000};
constexpr io::StaticPlateLimits plate{
    {decimal, 10000, 4096, source_bytes, 100000000, 10000000, 10000000, 512},
    {decimal, {16384, 100000}, 100000},
    1000000};
constexpr io::StaticFileLimits files{
    {{1},
     {2},
     acquisition.input,
     acquisition.input,
     acquisition.catalog,
     plate,
     basis,
     memory_bytes},
    acquisition.manifest,
    acquisition.manifest,
    {2 * source_bytes, 2 * (source_bytes + 1), 2 * (source_bytes + 1), 2 * source_bytes},
    256 * 1024};

numeric::Result<void> flutter(const io::CheckedCase&, const std::filesystem::path&,
                              const std::stop_token&);
numeric::Result<void> certify(const io::PreparedStaticPlate& model,
                              const io::StaticNumerics& policy,
                              const std::stop_token& stop) noexcept {
    const auto proof = structure::shell::PlateIntegration::prepare(
        model.trial(), policy.primary, policy.independent, basis.factor_bits,
        {trace, trace, policy.maximum_subdivisions}, trace, stop);
    if (!proof)
        return std::unexpected(proof.error());
    return {};
}
} // namespace
numeric::Result<void> prepare(const std::filesystem::path& path, const std::filesystem::path& si,
                              const std::stop_token& stop) noexcept {
    auto source = load_case(path, stop);
    if (!source)
        return std::unexpected(source.error());
    return prepare(*source, si, stop);
}
numeric::Result<void> prepare(const io::CheckedCase& source, const std::filesystem::path& si,
                              const std::stop_token& stop) noexcept try {
    using namespace io::schema_detail;
    const auto analysis = field(ExternalAccess::root(source.input().catalog()), "analysis");
    if (tag(analysis) == "flutter")
        return flutter(source, si, stop);
    if (tag(analysis) == "static" && tag(analysis, "physics") == "structural") {
        auto model = io::prepare_traction_files(source, si, files, stop);
        if (!model)
            return std::unexpected(model.error());
        return certify(model->plate.local, model->numerics, stop);
    }
    if (tag(analysis) == "transient" && tag(analysis, "physics") == "coupled") {
        auto model = io::prepare_prescribed_files(source.input(), si, files, stop);
        if (!model)
            return std::unexpected(model.error());
        return certify(model->equilibrium().plate(), model->equilibrium().numerics(), stop);
    }
    auto model = io::prepare_static_files(source.input(), si, files, stop);
    if (!model)
        return std::unexpected(model.error());
    return certify(model->plate(), model->numerics(), stop);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "prepare.analysis"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "prepare.analysis"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "prepare.analysis"));
}
namespace {
io::StaticRunLimits run_limits() {
    using namespace aero::detail;
    const io::Rational width(1, boost::multiprecision::cpp_int(1) << 80);
    const coupled::j1::Limits settings{
        {trace, trace, 20},
        {500000000, 8192},
        200000000,
        10000000,
        {width, width, width, width},
        {1000000, 1000000},
        {{128ULL << 20, 16ULL << 20, 2000, 10000000, 2000000, 40000000},
         Admission::Estimate,
         1e-9,
         20.,
         1e-6}};
    return {{{settings,
              {{P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
              20,
              1e-12},
             {64ULL << 20},
             trace,
             {},
             {},
             trace,
             1,
             1,
             1e-12,
             1e-12,
             1e-12},
            {trace, {500000000, 8192}, {32768, 100000}, 32, 200000000, 10000000},
            {}};
}
class Samples final : public io::PrescribedRecorder {
    const io::PrescribedInput& input_;
    io::ObservationLimits limits_;
    const std::stop_token& stop_;
    std::uint64_t cadence_;

public:
    std::optional<io::StaticObservations> first;
    std::vector<TimedSample> later;
    Samples(const io::PrescribedInput& input, io::ObservationLimits limits,
            const std::stop_token& stop, std::uint64_t cadence)
        : input_(input), limits_(limits), stop_(stop), cadence_(cadence) {}
    numeric::Result<void> begin(const coupled::j1::TransientModel&,
                                const io::PrescribedStart& start) noexcept override {
        auto result = io::observe_prescribed_plate(input_, start.initial, limits_, stop_);
        if (!result)
            return std::unexpected(result.error());
        first.emplace(std::move(*result));
        return {};
    }
    numeric::Result<void> accept(const coupled::j1::TransientModel&,
                                 const coupled::j1::AcceptedStep& step,
                                 const numeric::ExecutionRecord&) noexcept override try {
        const auto& state = *step.recovered.candidate;
        const auto index = state.wake()->epoch().value;
        if (index % cadence_ != 0 && state.current().time != input_.interval().end)
            return {};
        auto result = io::observe_prescribed_plate(input_, step, limits_, stop_);
        if (!result)
            return std::unexpected(result.error());
        later.push_back({index, std::move(*result)});
        return {};
    } catch (...) {
        return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "run.samples"));
    }
};
struct MaterialControls {
    io::StaticRunLimits cfg;
    coupled::j1::InitialLimits initial;
    coupled::j1::AdvanceLimits controls;
};
numeric::Result<MaterialControls> material_controls(const io::StaticNumerics* policy,
                                                    const io::Rational& requested,
                                                    unsigned intervals) {
    if (!policy->scales.aero || !policy->scales.structural_velocity)
        return std::unexpected(
            numeric::Failure(numeric::Code::InvalidInput, "run.interval_policy"));
    auto cfg = run_limits();
    cfg.wake_intervals = intervals;
    const auto& steady = cfg.solver.tangent.value;
    auto exact = trace;
    exact.integer_bits = 131072;
    cfg.observations.chart = exact;
    cfg.observations.exact.bits = exact.integer_bits;
    const auto& scales = policy->scales;
    auto lower = [](const io::Rational& x) {
        double d = x.convert_to<double>();
        if (!std::isfinite(d) || d <= 0)
            throw numeric::Code::PrecisionUnresolved;
        if (io::Rational(d) > x)
            d = std::nextafter(d, 0.);
        if (d <= 0)
            throw numeric::Code::PrecisionUnresolved;
        return d;
    };
    const auto force = lower(*std::ranges::min_element(scales.force_balance));
    const auto speed = lower(*std::ranges::min_element(*scales.structural_velocity));
    const auto length = lower(*std::ranges::min_element(scales.shell_position));
    const auto flow = lower(scales.aero->aero_residual);
    const auto h = lower(requested);
    const io::Rational radius = io::Rational(force) / 10000000000LL;
    const auto transport = io::material_transport(*policy, requested);
    if (!transport)
        return std::unexpected(transport.error());
    const coupled::j1::InitialLimits initial{
        {{exact, exact, std::min(20U, policy->maximum_subdivisions)},
         {steady.reference, steady.bytes, steady.actions, steady.conversion, steady.contact},
         {{1000000, steady.contact, cfg.solver.tangent.induction, 1e-18, 1e-18, 1e-18, 1e-12, 1e-12,
           *transport},
          2000,
          10000000,
          1e-12,
          flow,
          1e-15},
         flow,
         {radius, radius},
         {radius, radius}},
        {4096, 1024},
        {force, flow / h, speed / h, flow, length, speed},
        exact};
    const io::Rational tolerance = policy->absolute * io::Rational(force);
    coupled::j1::AdvanceLimits controls{
        {initial.transient, {64ULL << 20}, tolerance == 0 ? 0. : lower(tolerance), .25, 30, 12},
        4096,
        exact,
        io::Rational(speed) / 1000};
    controls.solve.endpoint.projection = exact;
    controls.solve.endpoint.projection->bytes = 24ULL << 30;
    controls.solve.endpoint.plate.integration.bytes = 24ULL << 30;
    // A zero physical allowance still needs a positive search budget
    // for derivatives. The primal force and its interval are checked
    // separately against the exact zero bound in the Newton solve.
    const auto search = tolerance == 0 ? radius : io::Rational(controls.solve.force_tolerance);
    const io::Rational allowance = search * io::Rational(controls.solve.linear_fraction) / 8;
    controls.solve.endpoint.value.reduced = allowance;
    controls.solve.endpoint.derivative.reduced = allowance;
    return MaterialControls{std::move(cfg), initial, std::move(controls)};
}
numeric::Result<std::string>
integrate(const io::CheckedCase& checked, const std::filesystem::path* resume,
          const std::string& destination, const std::filesystem::path& si,
          const io::Rational& requested, unsigned intervals, const std::stop_token& stop) {
    using namespace io::schema_detail;
    const auto& source = checked.input();
    auto prepared = io::prepare_prescribed_files(source, si, files, stop);
    const auto* policy = prepared ? &prepared->equilibrium().numerics() : nullptr;
    auto fail = [&](numeric::Failure failure) {
        return publish_static(source, destination, &requested, intervals, policy,
                              std::unexpected(failure), stop);
    };
    if (!prepared)
        return fail(prepared.error());
    if (requested != prepared->interval().step)
        return fail(numeric::Failure(numeric::Code::InvalidInput, "run.interval_step"));
    const auto root = ExternalAccess::root(source.catalog());
    const auto cadence =
        integer(field(field(field(root, "output"), "observations"), "every_steps"));
    if (cadence <= 0)
        return fail(numeric::Failure(numeric::Code::InvalidInput, "run.interval_policy"));
    // Reject the run when even the stored sample objects exceed the Case
    // budget, before allocating variable-size integer or CSV buffers.
    const auto max_bytes = integer(field(field(root, "resources"), "maximum_memory_bytes"));
    const auto requests =
        field(field(field(root, "output"), "observations"), "observations").size();
    const auto sample_count = prepared->interval().end / prepared->interval().step;
    const io::Rational stride = cadence;
    const io::Rational groups = (sample_count + stride - 1) / stride;
    const boost::multiprecision::cpp_int sample_bound = 1 + numerator(groups) / denominator(groups);
    if (max_bytes <= 0 ||
        sample_bound * (sizeof(TimedSample) +
                        io::Rational(requests) *
                            (sizeof(io::StaticObservation) + 6 * sizeof(io::ObservedComponent))) >
            max_bytes)
        return fail(numeric::Failure(numeric::Code::ResourceExceeded, "run.samples"));
    auto limits = material_controls(policy, requested, intervals);
    if (!limits)
        return fail(limits.error());
    const auto& [cfg, initial, controls] = *limits;
    const auto& exact = initial.work;
    Samples samples(*prepared, cfg.observations, stop, static_cast<std::uint64_t>(cadence));
    const auto shell = prepared->equilibrium().plate().input().data().shell;
    const auto checkpoint = field(field(root, "output"), "checkpoint");
    std::optional<io::PrescribedCheckpoint> disk;
    if (resume || tag(checkpoint) == "on") {
        constexpr io::ManifestLimits manifest{acquisition.input, 32ULL << 20, 256, 4,
                                              10000000,          32000000};
        const coupled::j1::EndpointHistoryLimits history{
            {{{10000000, exact, exact}, 10000000}, 32000000}, 64000000, exact};
        const io::CaseReplayLimits replay{{history, {256, 10000000, 32000000, exact}},
                                          exact,
                                          {4096, 4096, 64, {manifest, 256, 8, 64000000, 128000000}},
                                          plate.each,
                                          {10000, 10000000, 100000000, {16384, 100000}}};
        disk.emplace(io::PrescribedCheckpoint{
            checked, replay, {}, {}, static_cast<std::uint64_t>(max_bytes)});
        if (resume)
            disk->resume = *resume;
        if (tag(checkpoint) == "on") {
            const auto stride_save = integer(field(checkpoint, "every_steps"));
            const auto retain = integer(field(checkpoint, "retain"));
            const auto name = text(field(checkpoint, "directory"));
            // Only runs that need no eviction. Never remove a prior committed directory.
            if (stride_save <= 0 || retain <= 0 ||
                sample_count >= (io::Rational(retain) + 1) * stride_save || name == destination ||
                name.empty() || name.size() > 64 || !std::ranges::all_of(name, [](char c) {
                    return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-' || c == '_';
                }))
                return fail(numeric::Failure(numeric::Code::Unsupported, "run.checkpoint_policy"));
            disk->save.emplace(io::PrescribedCheckpoint::Save{
                std::string(name), static_cast<std::uint64_t>(stride_save),
                io::PrescribedCheckpoint::Root::Case});
        }
    }
    auto run = io::run_prescribed_plate(*prepared, {1, 1, shell, 1, 1}, cfg, initial, controls,
                                        stop, &samples, disk ? &*disk : nullptr);
    if (!run)
        return fail(run.error());
    if (resume && !samples.later.empty()) {
        const auto& first = samples.later.front();
        return publish_static(source, destination, &requested, intervals, policy,
                              Publication{first.values, run->execution, nullptr,
                                          std::span(samples.later).subspan(1), first.accepted},
                              stop);
    }
    if (!samples.first || samples.later.empty())
        return fail(numeric::Failure(numeric::Code::StaleGeneration, "run.samples"));
    return publish_static(source, destination, &requested, intervals, policy,
                          Publication{*samples.first, run->execution, nullptr, samples.later},
                          stop);
}
constexpr io::FlutterQueueLimits sweep_limits{16384, 100000, 100000};
constexpr io::FlutterAdmission sweep_admission{{16384, 100000}, 1000000, 64ULL << 20, {}};
numeric::EigenStamp sweep_stamp(coupled::transfer::Key key) noexcept {
    return {key.model, key.trial, key.generation, 1, 1, 1, 1, 1};
}
numeric::Result<void> check_candidate_normals(const io::CaseHistory& h, const io::CheckedMode& mode,
                                              numeric::EigenStamp stamp,
                                              const std::stop_token& stop) noexcept {
    // Zero multipliers have no preceding eigenframe or growth rate.
    if (!mode.rates.principal)
        return {};
    const auto rows = io::FlutterMode::normal_rows(h, mode.pair, stamp, trace, stop);
    if (!rows)
        return std::unexpected(rows.error());
    return io::check_modal_normals(h.input().numerics(), mode.pair.eigenvalue,
                                   h.endpoint().parent->wake()->circulation().size(), *rows, trace,
                                   stop);
}
numeric::Result<void> rank_shape(const io::PlateFields& data) noexcept {
    if (!data.window || !data.free_transport ||
        !coupled::j1::supports_static_rank(data.chordwise, data.spanwise, data.window->intervals))
        return std::unexpected(numeric::Failure(numeric::Code::Unsupported, "j1.static.rank"));
    return {};
}
numeric::Result<void> check_ranges(const io::FlutterSearch& search, const io::FlutterQueue& queue) {
    using numeric::Code;
    using numeric::Failure;
    // Every connected component needs at least two distinct endpoints
    // on every branch. This lower bound is not an estimate of coverage.
    if (queue.ranges().size() > search.maximum_points / 2)
        return std::unexpected(Failure(Code::ResourceExceeded, "flutter.maximum_points"));
    const auto components = queue.ranges().size() / search.covered_branches.size();
    for (auto id : search.covered_branches) {
        const auto branch = std::ranges::find(search.branches, id, &io::FlutterBranch::id);
        if (branch == search.branches.end() || !branch->sweep)
            return std::unexpected(Failure(Code::InvalidInput, "flutter.branch"));
        if (components > branch->sweep->maximum_points / 2)
            return std::unexpected(Failure(Code::ResourceExceeded, "flutter.branch_points"));
    }
    return {};
}
numeric::Result<void> flutter(const io::CheckedCase& source, const std::filesystem::path& si,
                              const std::stop_token& stop) {
    using namespace io::schema_detail;
    using numeric::Code;
    using numeric::Failure;
    io::FlutterProgress progress;
    auto search = io::prepare_flutter_search(source, si, files, stop);
    if (!search)
        return std::unexpected(search.error());
    const auto analysis = field(ExternalAccess::root(source.input().catalog()), "analysis");
    if (tag(field(field(analysis, "wake"), "retention")) != "closed_window")
        return std::unexpected(Failure(Code::Unsupported, "flutter.solver"));
    auto queue = io::FlutterQueue::make(*search, sweep_limits, stop);
    if (!queue)
        return std::unexpected(queue.error());
    if (auto valid = check_ranges(*search, *queue); !valid)
        return valid;
    // Endpoints exercise each branch and connected speed range without
    // solving an equilibrium or making a continuation claim.
    for (const auto& range : queue->ranges()) {
        for (const auto* speed : {&range.interval.lower, &range.interval.upper}) {
            auto point =
                io::prepare_flutter_point(source, si, files, range.branch, *speed, stop, progress);
            if (!point)
                return std::unexpected(point.error());
            const auto& data = point->plate().input().data();
            if (!data.window || data.source.digest != search->source.digest ||
                data.requirements.digest != search->requirements.digest)
                return std::unexpected(Failure(Code::StaleGeneration, "flutter.source"));
            if (auto valid = rank_shape(data); !valid)
                return valid;
            auto controls =
                material_controls(&point->numerics(), search->step, data.window->intervals);
            if (!controls)
                return std::unexpected(controls.error());
            auto proof = certify(point->plate(), point->numerics(), stop);
            if (!proof)
                return proof;
            auto clock =
                numeric::ExecutionBudget::start(progress.start, point->numerics().execution);
            if (!clock)
                return std::unexpected(clock.error());
            auto d = io::history_diagonal(*point, *clock, sweep_admission.each,
                                          sweep_admission.bytes, stop);
            if (!d)
                return std::unexpected(d.error());
            auto policy = io::read_flutter_arnoldi(*point, d->size(), sweep_admission, stop);
            if (!policy)
                return std::unexpected(policy.error());
        }
    }
    return {};
}
} // namespace
numeric::Result<RestoredSweep>
restore_sweep(const io::CheckedCase& checked, const std::filesystem::path& si,
              const io::CheckpointChunk& schedule, std::span<const io::CheckpointChunk> spectra,
              std::span<const io::CheckpointChunk> parents, const numeric::ExecutionBudget& budget,
              std::uint64_t bytes, const std::stop_token& stop,
              io::CaseHistory::AnchorSlot slot) noexcept try {
    using numeric::Code;
    auto take = []<class T>(numeric::Result<T>&& result) -> T {
        if (!result)
            throw result.error();
        return std::move(*result);
    };
    (void)take(budget.inspect(stop));
    auto search = take(io::prepare_flutter_search(checked, si, files, stop));
    const bool all = slot == io::CaseHistory::AnchorSlot::Trial;
    if (!all && slot != io::CaseHistory::AnchorSlot::Branch)
        throw Code::InvalidInput;
    if (spectra.size() > search.maximum_points || spectra.size() > trace.rows ||
        parents.size() > (all ? trace.rows : search.covered_branches.size()))
        throw Code::ResourceExceeded;
    struct Item {
        io::SpectrumIndex index;
        const io::CheckpointChunk* chunk;
    };
    std::vector<Item> ordered;
    ordered.reserve(spectra.size());
    for (const auto& chunk : spectra) {
        (void)take(budget.inspect(stop));
        auto index = take(io::inspect_regular_spectrum(chunk, search, trace, bytes, stop));
        ordered.push_back({std::move(index), &chunk});
    }
    std::ranges::sort(ordered, {}, [](const Item& item) { return item.index.trial.attempt; });
    RestoredSweep out{{trace, {trace.rows, trace.actions}}, {}, {}};
    std::map<std::uint64_t, std::uint64_t> last;
    for (auto& item : ordered) {
        const auto& t = item.index.trial;
        last[t.branch] = t.attempt;
        out.trials.push_back(std::move(item.index.trial));
    }
    (void)take(
        io::resume_flutter_queue(search, sweep_limits, out.trials, schedule, trace, bytes, stop));
    if ((all ? spectra.size() : last.size()) != parents.size())
        throw Code::CheckpointCorrupt;
    std::map<std::string_view, const io::CheckpointChunk*> by_name;
    for (const auto& chunk : parents)
        if (!by_name.emplace(chunk.name, &chunk).second)
            throw Code::CheckpointCorrupt;
    out.parents.resize(search.covered_branches.size());
    for (std::size_t i = 0; i < ordered.size(); ++i) {
        const auto& t = out.trials[i];
        auto input = take(io::prepare_flutter_point(checked, si, files, t.branch, t.speed, stop,
                                                    io::FlutterProgress(budget)));
        const auto& plate = input.plate().input();
        const auto& data = plate.data();
        if (!data.window || data.source.digest != t.source ||
            data.requirements.digest != t.requirements)
            throw Code::StaleGeneration;
        if (auto valid = rank_shape(data); !valid)
            throw valid.error();
        const coupled::transfer::Key key{1, t.attempt, data.shell, 1, 1};
        const auto flow = take(plate.conditions(key, t.step, data.window->intervals));
        auto endpoint = key;
        // material_model and CaseHistory each advance the trial once.
        endpoint.trial += 2;
        auto d = take(
            io::history_diagonal(input, budget, sweep_admission.each, sweep_admission.bytes, stop));
        auto policy = take(io::read_flutter_arnoldi(input, d.size(), sweep_admission, stop));
        const io::ModeBinding binding{t, policy, sweep_stamp(endpoint), d, endpoint, flow.origin};
        const auto n = take(io::regular_spectrum_order(input));
        auto packet = take(io::restore_regular_spectrum(
            *ordered[i].chunk, binding, ordered[i].index.count, n, trace, bytes, stop));
        auto added = out.track.restore(search, input, binding, budget, std::move(packet.roots),
                                       stop, std::move(packet.proof));
        if (!added)
            throw added.error();
        const bool latest = last.at(t.branch) == t.attempt;
        if (!all && !latest)
            continue;
        const auto it = by_name.find(all ? "flutter_point_v1_" + std::to_string(t.attempt)
                                         : "flutter_anchor_v1_" + std::to_string(t.branch));
        const auto pos = std::ranges::find(search.covered_branches, t.branch);
        if (it == by_name.end() || pos == search.covered_branches.end())
            throw Code::CheckpointCorrupt;
        auto controls =
            take(material_controls(&input.numerics(), search.step, data.window->intervals));
        auto saved = take(io::CaseHistory::restore_anchor(input, key, controls.cfg, *it->second,
                                                          trace, bytes, stop, slot));
        if (bool(saved->tangent()) != t.from.has_value() || saved->speed() != t.speed)
            throw Code::CheckpointCorrupt;
        // A full archive binds one equilibrium to every spectrum.
        // Branch-only journals are for mechanical diagnostics and cannot
        // certify modal constraints at earlier trial points.
        if (all) {
            auto history = take(io::CaseHistory::replay_flutter(
                std::move(input), key, controls.cfg, controls.controls.solve, saved, stop));
            for (const auto& root : out.track.points().back().roots) {
                (void)take(budget.inspect(stop));
                if (auto valid = check_candidate_normals(*history, root, binding.stamp, stop);
                    !valid)
                    throw valid.error();
            }
        }
        if (latest)
            out.parents[static_cast<std::size_t>(pos - search.covered_branches.begin())] =
                std::move(saved);
    }
    (void)take(budget.inspect(stop));
    return out;
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "flutter.restore"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "flutter.restore"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::CheckpointCorrupt, "flutter.restore"));
}
numeric::Result<void> visit_flutter(const io::CheckedCase& checked, const std::filesystem::path& si,
                                    FlutterVisitor& visitor, const std::stop_token& stop,
                                    FlutterStatus* status, const FlutterRestart* restart,
                                    numeric::ExecutionBudget::Clock::time_point validated,
                                    std::optional<io::SourceDigest> expected_si) noexcept try {
    using namespace io::schema_detail;
    using numeric::Code;
    using numeric::Failure;
    if (status)
        *status = {};
    io::FlutterProgress progress;
    progress.start = validated;
    if (restart) {
        auto live = restart->budget.inspect(stop);
        if (!live)
            return std::unexpected(live.error());
        progress = io::FlutterProgress(restart->budget);
    }
    auto search = io::prepare_flutter_search(checked, si, files, stop);
    if (!search)
        return std::unexpected(search.error());
    if (expected_si && *expected_si != search->requirements.digest)
        return std::unexpected(Failure(Code::StaleGeneration, "flutter.requirements"));
    const auto analysis = field(ExternalAccess::root(checked.input().catalog()), "analysis");
    if (tag(field(field(analysis, "wake"), "retention")) != "closed_window")
        return std::unexpected(Failure(Code::Unsupported, "flutter.solver"));

    if (status)
        status->requirements = search->requirements.digest;
    constexpr auto caps = sweep_limits;
    auto queue = restart
                     ? io::resume_flutter_queue(*search, caps, restart->spectra, restart->schedule,
                                                trace, restart->chunk_bytes, stop)
                     : io::FlutterQueue::make(*search, caps, stop);
    if (!queue)
        return std::unexpected(queue.error());
    // Transfer the final ranges on every exit without copying the journal
    // or allocating in a failure path.
    struct ReportRanges {
        FlutterStatus* output;
        io::FlutterQueue& schedule;
        ~ReportRanges() {
            if (output)
                output->unresolved = std::move(schedule).release_ranges();
        }
    } report_ranges{status, *queue};
    if (auto valid = check_ranges(*search, *queue); !valid)
        return std::unexpected(valid.error());
    std::vector<io::CaseHistory::Parent> anchors(search->covered_branches.size());
    if (restart) {
        const auto stale = std::unexpected(Failure(Code::StaleGeneration, "flutter.anchors"));
        if (restart->anchors.size() != anchors.size())
            return stale;
        const auto window = restart->budget.window().cumulative;
        std::map<std::uint64_t, const io::FlutterTrial*> latest;
        for (const auto& trial : restart->spectra) {
            if (stop.stop_requested())
                return std::unexpected(Failure(Code::Cancelled, "flutter.anchors"));
            latest[trial.branch] = &trial;
        }
        for (std::size_t i = 0; i < anchors.size(); ++i) {
            const auto id = search->covered_branches[i];
            const auto entry = latest.find(id);
            const auto& saved = restart->anchors[i];
            if (entry == latest.end()) {
                if (saved)
                    return stale;
                continue;
            }
            const auto* prior = entry->second;
            if (!saved ||
                !saved->matches(search->source.digest, search->requirements.digest, id,
                                progress.start, window.limit.iterations - progress.iterations) ||
                saved->speed() != prior->speed ||
                saved->equilibrium().branch.conditions.key.generation != prior->attempt)
                return stale;
            anchors[i] = saved;
        }
        if (status && !restart->spectra.empty())
            status->accepted = restart->spectra.back();
    }
    for (;;) {
        auto scheduled = queue->next(stop);
        if (!scheduled)
            return std::unexpected(scheduled.error());
        if (!*scheduled)
            break;
        const auto& trial = **scheduled;
        if (status)
            status->pending = trial;
        const auto branch =
            std::ranges::find(search->branches, trial.branch, &io::FlutterBranch::id);
        const auto pos = std::ranges::find(search->covered_branches, trial.branch);
        const auto interval = std::ranges::find_if(search->intervals, [&](const auto& span) {
            return span.lower <= trial.speed && trial.speed <= span.upper;
        });
        if (branch == search->branches.end() || pos == search->covered_branches.end() ||
            interval == search->intervals.end())
            return std::unexpected(Failure(Code::StaleGeneration, "flutter.trial"));
        auto& anchor = anchors[static_cast<std::size_t>(pos - search->covered_branches.begin())];
        if (trial.from && (!anchor || anchor->speed() != *trial.from ||
                           anchor->equilibrium().branch.conditions.key.generation != trial.parent))
            return std::unexpected(Failure(Code::StaleGeneration, "flutter.parent"));
        auto point = io::prepare_flutter_point(checked, si, files, trial.branch, trial.speed, stop,
                                               progress);
        if (!point)
            return std::unexpected(point.error());
        const auto& data = point->plate().input().data();
        if (!data.window || data.source.digest != search->source.digest ||
            data.requirements.digest != search->requirements.digest)
            return std::unexpected(Failure(Code::StaleGeneration, "flutter.source"));
        if (auto valid = rank_shape(data); !valid)
            return valid;
        auto clock = numeric::ExecutionBudget::start(progress.start, point->numerics().execution);
        if (!clock)
            return std::unexpected(clock.error());
        if (!progress.window())
            progress = io::FlutterProgress(*clock);
        auto limits = material_controls(&point->numerics(), search->step, data.window->intervals);
        if (!limits)
            return std::unexpected(limits.error());
        const auto proof = certify(point->plate(), point->numerics(), stop);
        if (!proof)
            return std::unexpected(proof.error());
        const coupled::transfer::Key key{1, trial.attempt, data.shell, 1, 1};
        auto history =
            trial.from ? io::CaseHistory::continue_flutter(std::move(*point), key, limits->cfg,
                                                           limits->controls.solve, *anchor, stop)
                       : io::CaseHistory::prepare_flutter(std::move(*point), key, limits->cfg,
                                                          limits->controls.solve, stop);
        if (!history)
            return std::unexpected(history.error());
        const auto spent = (*history)->execution(stop);
        if (!spent)
            return std::unexpected(spent.error());
        progress.iterations += spent->spent.iterations;
        auto candidate = (*history)->anchor();
        auto visit = visitor.visit(*search, *branch, *interval, trial, std::move(*history), stop);
        if (!visit)
            return std::unexpected(visit.error());
        auto end = clock->inspect(stop);
        if (!end)
            return std::unexpected(end.error());
        auto accepted = queue->submit(
            trial, trial.from ? io::FlutterReport::Corrected : io::FlutterReport::Seed, stop);
        if (!accepted)
            return std::unexpected(accepted.error());
        if (status) {
            status->accepted = std::move(status->pending);
            status->pending.reset();
            status->residual.reset();
        }
        anchor = std::move(candidate);
        auto saved = visitor.accepted(*queue, anchors, progress, stop);
        if (!saved)
            return std::unexpected(saved.error());
    }
    for (const auto& range : queue->ranges()) {
        if (range.state == io::FlutterState::PointLimit)
            return std::unexpected(Failure(Code::ResourceExceeded, "flutter.point_limit"));
        if (range.state != io::FlutterState::ReachedUpper)
            return std::unexpected(
                Failure(Code::EigenCoverageUnresolved, "flutter.unresolved_range"));
    }
    return {};
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "flutter.visit"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "flutter.visit"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "flutter.visit"));
}
numeric::Result<FlutterSession>
prepare_flutter_session(const io::CheckedCase& checked, const std::filesystem::path& si,
                        const std::filesystem::path* resume,
                        numeric::ExecutionBudget::Clock::time_point validated,
                        const std::stop_token& stop) noexcept try {
    using namespace io::schema_detail;
    using numeric::Code;
    using numeric::Failure;
    using U = std::uint64_t;
    auto take = []<class T>(numeric::Result<T>&& x) -> T {
        if (!x)
            throw x.error();
        return std::move(*x);
    };
    const auto root = ExternalAccess::root(checked.input().catalog());
    const auto output_policy = field(root, "output");
    const auto config = field(output_policy, "checkpoint");
    const bool write = tag(config) == "on";
    if (root.find("restart"))
        throw Failure(resume ? Code::InvalidInput : Code::Unsupported, "flutter.restart");
    std::optional<io::SourceDigest> requirements;
    std::optional<FlutterArchive> archive;
    std::optional<io::FlutterDirectory> loaded;
    std::optional<RestoredSweep> restored;
    U storage{};

    if (resume || write) {
        auto search = take(io::prepare_flutter_search(checked, si, files, stop));
        requirements = search.requirements.digest;
        const auto resources = field(root, "resources");
        const auto available = integer(field(resources, "maximum_memory_bytes"));
        const auto temporary = integer(field(resources, "checkpoint_temporary_bytes"));
        if (available <= 0 || (write && temporary <= 0))
            throw Failure(Code::ResourceExceeded, "flutter.checkpoint_bytes");
        storage = std::min<U>(memory_bytes, static_cast<U>(available));
        const auto capacity = std::min<U>(storage, write ? static_cast<U>(temporary) : storage);
        io::checkpoint_detail::DirectoryLimits limits{
            {acquisition.input, storage, 3 * trace.rows + 4, 4, capacity, capacity},
            3 * trace.rows + 5,
            1,
            storage,
            2 * capacity};
        U stride{}, retain{};
        std::string name;
        if (write) {
            const auto every = integer(field(config, "every_steps"));
            const auto keep = integer(field(config, "retain"));
            name = text(field(config, "directory"));
            if (every <= 0 || keep <= 0 || name == text(field(output_policy, "directory")) ||
                name.empty() || name.size() > 64 || !std::ranges::all_of(name, [](char c) {
                    return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-' || c == '_';
                }))
                throw Failure(Code::Unsupported, "run.checkpoint_policy");
            stride = static_cast<U>(every);
            retain = static_cast<U>(keep);
            (void)io::reference_detail::RestartAccess::root(checked.input());
        }
        // Only prepare the first Case, never re-solve it to derive the identity.
        const auto first =
            take(take(io::FlutterQueue::make(search, sweep_limits, stop)).next(stop));
        if (!first)
            throw Code::InvalidInput;
        io::FlutterProgress initial;
        initial.start = validated;
        const auto input = take(io::prepare_flutter_point(checked, si, files, first->branch,
                                                          first->speed, stop, initial));
        const auto& data = input.plate().input().data();
        if (!data.window || data.source.digest != search.source.digest ||
            data.requirements.digest != search.requirements.digest)
            throw Code::StaleGeneration;
        if (auto valid = rank_shape(data); !valid)
            throw valid.error();
        const auto controls =
            take(material_controls(&input.numerics(), search.step, data.window->intervals));
        const auto ids = take(io::flutter_fingerprints(
            input, controls.cfg, controls.controls.solve, std::nullopt, trace,
            {10000, 1ULL << 24, 10000000, sweep_admission.each}, stop));
        if (resume) {
            loaded.emplace(
                take(io::acquire_flutter(*resume, ids, limits, io::FlutterContents::AllPoints,
                                         validated, input.numerics().execution, {}, stop)));
            restored.emplace(take(restore_sweep(checked, si, loaded->schedule, loaded->spectra,
                                                loaded->points, loaded->budget, capacity, stop,
                                                io::CaseHistory::AnchorSlot::Trial)));
            if (restored->trials.empty() || loaded->saved.number != restored->trials.back().attempt)
                throw Code::CheckpointCorrupt;
            (void)take(io::restore_flutter_scan_chunks(loaded->critical, restored->track,
                                                       sweep_limits, trace, capacity, stop));
        }
        if (write) {
            archive.emplace(FlutterArchive{checked,
                                           std::move(search),
                                           ids,
                                           limits,
                                           trace,
                                           sweep_limits,
                                           std::move(name),
                                           stride,
                                           retain,
                                           capacity,
                                           resume != nullptr,
                                           io::reference_detail::Handle{},
                                           {},
                                           {}});
            if (loaded) {
                archive->points = std::move(loaded->points);
                archive->spectra = std::move(loaded->spectra);
                for (const auto* group : {&archive->points, &archive->spectra})
                    for (const auto& record : *group) {
                        if (record.bytes.size() > archive->remaining)
                            throw Code::ResourceExceeded;
                        archive->remaining -= record.bytes.size();
                    }
            }
        }
    }
    if (loaded) {
        loaded->critical = {};
        loaded->spectra = {};
        loaded->points = {};
    }
    return FlutterSession{requirements, std::move(archive), std::move(loaded), std::move(restored),
                          storage};
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "flutter.checkpoint"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "flutter.checkpoint"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "flutter.checkpoint"));
}
namespace {
using numeric::Code;
using numeric::Failure;
template <class T>
T require_comparison(numeric::Result<T>&& result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
void inspect(const FlutterSession& s, const std::stop_token& stop) {
    if (!s.loaded || !s.restored || !s.requirements)
        throw Failure(Code::CheckpointIncompatible, "flutter.comparison.missing");
    (void)require_comparison(s.loaded->budget.inspect(stop));
}
const io::TrackedSpectrum& restored_point(const FlutterSession& s, std::uint64_t attempt,
                                          const std::stop_token& stop) {
    inspect(s, stop);
    const auto& sweep = *s.restored;
    if (sweep.trials.empty() || sweep.trials.size() != sweep.track.points().size() ||
        s.loaded->saved.number != sweep.trials.back().attempt)
        throw Code::CheckpointCorrupt;
    std::size_t i = 0;
    for (const auto& p : sweep.track.points()) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (p.trial != sweep.trials.at(i++) || p.trial.requirements != *s.requirements ||
            !p.regularity || p.roots.empty() || p.modes.size() != p.roots.size())
            throw Code::CheckpointCorrupt;
        if (p.trial.attempt == attempt)
            return p;
    }
    throw Failure(Code::CheckpointIncompatible, "flutter.comparison.trial");
}
template <class T, class F>
numeric::Result<T> compare_saved(const FlutterSession& coarse, const FlutterSession& fine,
                                 std::uint64_t attempt, const std::stop_token& stop,
                                 io::RefinementAxis axis, const F& evaluate) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (axis != io::RefinementAxis::Step && axis != io::RefinementAxis::Duration)
        throw Code::StaleGeneration;
    const auto& a = restored_point(coarse, attempt, stop);
    const auto& b = restored_point(fine, attempt, stop);
    if (a.trial.branch != b.trial.branch || a.trial.speed != b.trial.speed ||
        a.trial.parent != b.trial.parent || a.trial.from != b.trial.from ||
        a.trial.step != (axis == io::RefinementAxis::Step ? 2 : 1) * b.trial.step)
        throw Code::StaleGeneration;
    auto cap = trace;
    cap.bytes = std::min({cap.bytes, coarse.storage_bytes, fine.storage_bytes});
    auto value = evaluate(a, b, cap);
    inspect(coarse, stop);
    inspect(fine, stop);
    return value;
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (Code c) {
    return std::unexpected(Failure(c, "flutter.comparison"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.comparison"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.comparison"));
}
} // namespace
numeric::Result<io::StepComparison> compare_restored_trials(FlutterComparisonInput coarse,
                                                            FlutterComparisonInput fine,
                                                            std::uint64_t attempt,
                                                            const std::stop_token& stop,
                                                            io::RefinementAxis axis) noexcept {
    return compare_saved<io::StepComparison>(
        coarse.session, fine.session, attempt, stop, axis,
        [&](const auto& a, const auto& b, const auto& cap) {
            struct Prepared {
                io::StaticInput input;
                io::FlutterSearch search;
                MaterialControls settings;
                io::RefinementPoint point(const io::TrackedSpectrum& data) const& {
                    return {input, search, data, settings.cfg, settings.controls.solve};
                }
            };
            auto prepare_side = [&](FlutterComparisonInput side, const io::FlutterTrial& trial) {
                const auto& budget = side.session.loaded->budget;
                auto search = require_comparison(
                    io::prepare_flutter_search(side.source, side.si, files, stop));
                if (search.source.digest != trial.source ||
                    search.requirements.digest != trial.requirements || search.step != trial.step)
                    throw Code::StaleGeneration;
                auto input = require_comparison(
                    io::prepare_flutter_point(side.source, side.si, files, trial.branch,
                                              trial.speed, stop, io::FlutterProgress(budget)));
                const auto& data = input.plate().input().data();
                if (auto shape = rank_shape(data); !shape)
                    throw shape.error();
                auto controls = require_comparison(
                    material_controls(&input.numerics(), search.step, data.window->intervals));
                inspect(side.session, stop);
                return Prepared{std::move(input), std::move(search), std::move(controls)};
            };
            const auto left = prepare_side(coarse, a.trial), right = prepare_side(fine, b.trial);
            return io::compare_steps(left.point(a), right.point(b), cap,
                                     {10000, 1ULL << 24, 10000000, sweep_admission.each},
                                     {{cap.rows, cap.actions}, cap.integer_bits, cap.bytes}, stop,
                                     axis);
        });
}
numeric::Result<io::LoadComparison> compare_restored_loads(const io::StepComparison& steps,
                                                           const FlutterSession& coarse,
                                                           const FlutterSession& fine,
                                                           std::size_t pair,
                                                           const std::stop_token& stop) noexcept {
    return compare_saved<io::LoadComparison>(coarse, fine, steps.coarse_source.trial.attempt, stop,
                                             steps.axis,
                                             [&](const auto& a, const auto& b, const auto& cap) {
                                                 return steps.loads(a, b, pair, cap, stop);
                                             });
}
numeric::Result<io::RefinementTrend>
compare_restored_trend(io::StepChoice first, io::StepChoice second, const FlutterSession& coarse,
                       const FlutterSession& middle, const FlutterSession& fine,
                       const std::stop_token& stop) noexcept {
    const auto attempt = first.comparison.coarse_source.trial.attempt;
    return compare_saved<io::RefinementTrend>(
        coarse, middle, attempt, stop, first.comparison.axis,
        [&](const auto& a, const auto& b, auto cap) {
            const auto& c = restored_point(fine, attempt, stop);
            cap.bytes = std::min(cap.bytes, fine.storage_bytes);
            auto result = io::compare_three_levels(first, second, a, b, c, cap, stop);
            inspect(fine, stop);
            return result;
        });
}
numeric::Result<io::RefinementEdge>
compare_restored_edge(io::StepChoice parent, io::StepChoice child, const FlutterSession& coarse,
                      const FlutterSession& fine, const std::stop_token& stop) noexcept {
    return compare_saved<io::RefinementEdge>(
        coarse, fine, child.comparison.coarse_source.trial.attempt, stop, child.comparison.axis,
        [&](const auto& a, const auto& b, const auto& cap) {
            const auto id = parent.comparison.coarse_source.trial.attempt;
            const io::AcceptedPair from{restored_point(coarse, id, stop),
                                        restored_point(fine, id, stop)};
            return io::compare_speed_edge(parent, from, child, {a, b}, cap, stop);
        });
}
numeric::Result<io::FlutterTrack>
track_flutter(const io::CheckedCase& checked, const std::filesystem::path& si,
              const std::stop_token& stop, FlutterStatus* status,
              const std::filesystem::path* resume,
              numeric::ExecutionBudget::Clock::time_point validated) noexcept try {
    if (status)
        *status = {};
    struct CheckCandidates final : FlutterVisitor {
        FlutterStatus* report{};
        FlutterArchive* archive{};
        numeric::Result<void> accepted(const io::FlutterQueue& queue,
                                       std::span<const io::CaseHistory::Parent>,
                                       const io::FlutterProgress& progress,
                                       const std::stop_token& token) noexcept override {
            if (!archive)
                return {};
            return archive->publish(queue, spectra, progress, token);
        }
        io::FlutterTrack spectra{trace, {trace.rows, trace.actions}};
        numeric::Result<void> visit(const io::FlutterSearch& search,
                                    const io::FlutterBranch& branch, const io::FlutterInterval&,
                                    const io::FlutterTrial& trial, io::CaseHistory::Owner history,
                                    const std::stop_token& token) noexcept override try {
            const auto key = history->endpoint_key();
            // Local revisions for this fixed history layout, SI scaling,
            // two-word arithmetic, direct map and Arnoldi implementation.
            const auto stamp = sweep_stamp(key);
            const io::Rational gap(1, boost::multiprecision::cpp_int(1) << 80);
            const io::ExtractionWork work{stamp, trace, gap, gap, gap, 1e-12};
            constexpr auto admission = sweep_admission;
            auto point = io::FlutterExtraction::prepare(std::move(history), admission, work, token);
            if (!point)
                return std::unexpected(point.error());
            auto batch = (*point)->extract(token);
            if (!batch) {
                if (report) {
                    const auto& policy = (*point)->policy();
                    report->extraction_failure = FlutterStatus::ExtractionFailure{
                        batch.error().diagnostics, policy.forward, policy.limits.iterations};
                }
                return std::unexpected(batch.error().cause);
            }
            const auto& limits = (*point)->policy().limits;
            if (batch->diagnostics.bytes > limits.bytes)
                return std::unexpected(
                    numeric::Failure(numeric::Code::ResourceExceeded, "flutter.rank"));
            auto proof = (*point)->history().verify_regularity(
                run_limits().solver,
                {limits.order, limits.bytes - batch->diagnostics.bytes, 100000000,
                 trace.integer_bits},
                token);
            if (!proof)
                return std::unexpected(proof.error());
            auto added = spectra.append(
                search, trial, (*point)->history(), stamp, batch->candidates.size(),
                [&](std::size_t i) {
                    std::optional<numeric::ResidualCheck> residual;
                    auto pair = (*point)->check_right(*batch, i, branch.id, token,
                                                      report ? &residual : nullptr);
                    if (!pair && report && residual)
                        report->residual = FlutterStatus::Rejection{i, *residual};
                    if (pair) {
                        const auto valid =
                            check_candidate_normals((*point)->history(), *pair, stamp, token);
                        if (!valid)
                            return decltype(pair)(std::unexpected(valid.error()));
                    }
                    return pair;
                },
                token, std::move(*proof));
            if (!added || !archive)
                return added;
            const auto& h = (*point)->history();
            const io::ModeBinding binding{trial, (*point)->policy(), stamp, (*point)->diagonal(),
                                          key,   h.endpoint().origin};
            return archive->capture(h, binding, spectra.points().back(), token);
        } catch (const std::bad_alloc&) {
            return std::unexpected(
                numeric::Failure(numeric::Code::ResourceExceeded, "flutter.candidates"));
        } catch (...) {
            return std::unexpected(
                numeric::Failure(numeric::Code::PrecisionUnresolved, "flutter.candidates"));
        }
    } candidates;
    candidates.report = status;
    auto session = prepare_flutter_session(checked, si, resume, validated, stop);
    if (!session)
        return std::unexpected(session.error());
    if (session->archive)
        candidates.archive = &*session->archive;
    std::optional<FlutterRestart> restart;
    if (session->restored) {
        auto& previous = *session->restored;
        auto& loaded = *session->loaded;
        restart.emplace(FlutterRestart{loaded.schedule, previous.trials, previous.parents,
                                       loaded.budget, memory_bytes});
        candidates.spectra = std::move(previous.track);
    }
    auto visited = visit_flutter(checked, si, candidates, stop, status,
                                 restart ? &*restart : nullptr, validated, session->requirements);
    if (!visited) {
        if (status && status->accepted)
            status->spectra.emplace(std::move(candidates.spectra));
        return std::unexpected(visited.error());
    }
    return std::move(candidates.spectra);
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "flutter.checkpoint"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "flutter.checkpoint"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "flutter.checkpoint"));
}
numeric::Result<std::string> run_static(const io::CheckedCase& checked,
                                        const std::filesystem::path& si,
                                        std::optional<std::string_view> seconds, unsigned intervals,
                                        const std::stop_token& stop,
                                        const std::filesystem::path* resume) noexcept try {
    const auto validated = numeric::ExecutionBudget::Clock::now();
    const auto& source = checked.input();
    auto origin = source.check_origin(resume ? io::CaseUse::Resume : io::CaseUse::Run);
    if (!origin)
        return std::unexpected(origin.error());
    const auto analysis = io::schema_detail::field(
        io::schema_detail::ExternalAccess::root(source.catalog()), "analysis");
    const bool transient = io::schema_detail::tag(analysis) == "transient" &&
                           io::schema_detail::tag(analysis, "physics") == "coupled";
    if (resume && !transient && io::schema_detail::tag(analysis) != "flutter")
        return std::unexpected(numeric::Failure(numeric::Code::Unsupported, "resume.analysis"));
    if (io::schema_detail::tag(analysis) == "flutter") {
        if (seconds || intervals != 1)
            return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "run.no_wake"));
        auto destination = static_destination(source, true);
        if (!destination)
            return std::unexpected(destination.error());
        FlutterStatus status;
        auto tracked = track_flutter(checked, si, stop, &status, resume, validated);
        if (tracked)
            status.spectra.emplace(std::move(*tracked));
        auto failure = tracked ? numeric::Failure(numeric::Code::EigenCoverageUnresolved,
                                                  "flutter.coverage_unresolved")
                               : tracked.error();
        if (!status.requirements || stop.stop_requested())
            return std::unexpected(failure);
        return publish_static(source, *destination, nullptr, 0, nullptr, std::unexpected(failure),
                              stop, &status);
    }
    if (io::schema_detail::tag(analysis) == "static" &&
        io::schema_detail::tag(analysis, "physics") == "structural") {
        if (seconds)
            return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "run.no_wake"));
        auto destination = static_destination(source);
        if (!destination)
            return std::unexpected(destination.error());
        auto input = io::prepare_traction_files(checked, si, files, stop);
        if (!input)
            return publish_static(source, *destination, nullptr, 0, nullptr,
                                  std::unexpected(input.error()), stop);
        const auto run = io::run_traction_plate(checked, *input, run_limits().observations,
                                                basis.factor_bits, stop);
        if (!run)
            return publish_static(source, *destination, nullptr, 0, &input->numerics,
                                  std::unexpected(run.error()), stop);
        return publish_static(source, *destination, nullptr, 0, &input->numerics,
                              Publication{run->observations, run->execution, &run->comparison},
                              stop);
    }
    if (!seconds)
        return std::unexpected(
            numeric::Failure(numeric::Code::InvalidInput, "run.wake_age_step_seconds"));
    auto recipe = io::SiRecipe::requirement(io::DecimalLiteral{*seconds}, {0, 0, 1, 0}, decimal);
    if (!recipe)
        return std::unexpected(recipe.error());
    auto step = recipe->materialize({16384, 100000});
    if (!step)
        return std::unexpected(step.error());
    if (*step <= 0)
        return std::unexpected(
            numeric::Failure(numeric::Code::InvalidInput, "run.wake_age_step_seconds"));
    if (!intervals)
        return std::unexpected(
            numeric::Failure(numeric::Code::InvalidInput, "run.wake_age_intervals"));
    auto destination = static_destination(source, transient);
    if (!destination)
        return std::unexpected(destination.error());
    if (transient)
        return integrate(checked, resume, *destination, si, *step, intervals, stop);
    auto model = io::prepare_static_files(source, si, files, stop);
    if (!model)
        return publish_static(source, *destination, &*step, intervals, nullptr,
                              std::unexpected(model.error()), stop);
    auto limits = run_limits();
    limits.wake_intervals = intervals;
    auto result = io::run_static_plate(*model, {1, 1, model->plate().input().data().shell, 1, 1},
                                       *step, limits, stop);
    if (!result)
        return publish_static(source, *destination, &*step, intervals, &model->numerics(),
                              std::unexpected(result.error()), stop);
    return publish_static(source, *destination, &*step, intervals, &model->numerics(),
                          Publication{result->observations, result->execution, nullptr}, stop);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "run.interval_policy"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "run.alloc"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "run.input"));
}
numeric::Result<std::string> run_static(const std::filesystem::path& path,
                                        const std::filesystem::path& si,
                                        std::optional<std::string_view> seconds, unsigned intervals,
                                        const std::stop_token& stop,
                                        const std::filesystem::path* resume) noexcept {
    auto source = load_case(path, stop);
    if (!source)
        return std::unexpected(source.error());
    return run_static(*source, si, seconds, intervals, stop, resume);
}
} // namespace uvlas::app
