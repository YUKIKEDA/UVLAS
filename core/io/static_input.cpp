#include "io/flutter_search.hpp"
#include "io/input_quotas.hpp"
#include "io/reference_native.hpp"
#include "io/schema_detail.hpp"
#include "io/speed_detail.hpp"
#include "io/static_files.hpp"

#include <algorithm>
#include <type_traits>
#include <utility>

namespace uvlas::io {
namespace {
template <class T>
T require(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
} // namespace
StaticInput::StaticInput(FieldCatalog&& catalog, PreparedStaticPlate&& plate,
                         StaticNumerics&& numerics, std::optional<SiRows>&& matched,
                         std::chrono::steady_clock::time_point validated_at) noexcept
    : catalog_(std::move(catalog)),
      plate_(std::move(plate)),
      numerics_(std::move(numerics)),
      matched_(std::move(matched)),
      validated_at_(validated_at) {}
namespace static_detail {
class Preparation {
public:
    template <class Parent, bool Flutter>
    using Prepared = std::conditional_t<
        Flutter, FlutterSearch,
        std::conditional_t<std::is_same_v<Parent, CheckedCase>, TractionInput, StaticInput>>;

    template <bool Flutter = false, class Parent = ReferenceInput, class Acquire>
    static numeric::Result<Prepared<Parent, Flutter>>
    run(Acquire acquire, const StaticInputLimits& limits, const std::stop_token& stop,
        const Parent* parent = nullptr, InitialInterval* interval = nullptr,
        InitialShellInput* initial = nullptr, const speed_detail::Point* point = nullptr) noexcept
        try {
        const auto* source = [&]() -> const ReferenceInput* {
            if constexpr (std::is_same_v<Parent, CheckedCase>)
                return &parent->input();
            else
                return parent;
        }();
        const auto poll = [&] {
            if (stop.stop_requested())
                throw numeric::Failure{numeric::Code::Cancelled, "static.input"};
        };
        DocumentBudget budget{limits.document_bytes};
        auto read = [&](SourceId id, Envelope kind, InputLimits policy) {
            poll();
            auto bytes = acquire(kind, policy.source, budget);
            std::optional<InputDiagnostic> diag;
            return require(read_document(bytes, id, kind, policy, budget, diag));
        };
        auto si_limits = limits.si_document;
        auto scan = [&](const InputDocument& document) {
            std::optional<CatalogIssue> issue;
            auto result = require(catalog_fields(document, limits.catalog, budget, stop, issue));
            si_limits = schema_detail::apply_quotas(document, si_limits);
            return result;
        };
        auto catalog = [&] {
            if (!source)
                return scan(read(limits.case_id, Envelope::Case, limits.case_document));
            poll();
            const auto& document = source->catalog_.source_;
            const auto identity = document.identity();
            if (!source->origin_ || !identity || identity->source.value != limits.case_id.value)
                throw numeric::Failure{numeric::Code::InvalidInput, "static.source"};
            if (!document.within_quotas(limits.case_document))
                throw numeric::Failure{numeric::Code::ResourceExceeded, "static.source"};
            return scan(document);
        }();
        if (!std::is_same_v<Parent, CheckedCase> && !catalog.files().empty())
            return std::unexpected(numeric::Failure{numeric::Code::Unsupported, "static.external"});
        auto request = read(limits.si_id, Envelope::SiRequirements, si_limits);
        poll();
        const auto validated = point ? point->start : std::chrono::steady_clock::now();
        std::optional<StaticPlateIssue> plate_issue;
        auto policy = [&](const StaticPlate& plate) {
            std::optional<std::int64_t> node;
            return require(read_static_numerics(catalog, plate, limits.plate.each.exact,
                                                limits.plate.actions, budget, stop, node));
        };
        if constexpr (Flutter) {
            return read_flutter_search(catalog, request, limits.plate, budget, stop);
        } else if constexpr (std::is_same_v<Parent, CheckedCase>) {
            ExternalLimits external{limits.case_document, limits.catalog.token,
                                    limits.plate.each.exact, limits.plate.actions};
            auto plate =
                require(prepare_traction_plate(*parent, request, limits.plate, limits.preparation,
                                               external, budget, stop, plate_issue));
            auto numerics = policy(plate.local.input());
            poll();
            return TractionInput{std::move(plate), std::move(numerics), validated};
        } else {
            const auto selected = point ? point->flutter_branch : std::nullopt;
            if (selected) {
                const auto search =
                    require(read_flutter_search(catalog, request, limits.plate, budget, stop));
                if (!std::ranges::any_of(search.intervals, [&](const auto& range) {
                        return point->speed >= range.lower && point->speed <= range.upper;
                    }))
                    throw numeric::Failure(numeric::Code::InvalidInput, "flutter.speed");
                if (point->speed == 0)
                    throw numeric::Failure(numeric::Code::Unsupported, "speed.zero_free_wake_seed");
            }
            auto input = require(read_static_plate(catalog, request, limits.plate, budget, stop,
                                                   plate_issue, interval, selected));
            auto numerics = policy(input);
            if (selected && !numerics.scales.structural_velocity)
                throw numeric::Failure(numeric::Code::InvalidInput, "flutter.structural_velocity");
            if (point) {
                if (point->window) {
                    auto& limit = numerics.execution;
                    limit.nanoseconds = std::min(limit.nanoseconds, point->window->nanoseconds);
                    limit.iterations = std::min(limit.iterations, point->window->iterations);
                }
                auto& remaining = numerics.execution.iterations;
                if (point->iterations > remaining)
                    throw numeric::Failure(numeric::Code::ResourceExceeded, "speed.iterations");
                remaining -= point->iterations;
                input.wind_ = speed_detail::project(input.fields_, catalog, point->speed,
                                                    limits.plate.each.exact);
            }
            auto plate = require(prepare_static_plate(std::move(input), limits.preparation, stop));
            std::optional<SiRows> matched;
            if (interval && initial) {
                std::optional<SiMapIssue> issue;
                matched.emplace(
                    require(catalog.match(request, limits.plate.match, budget, stop, issue)));
                const auto patch = plate.trial().patch;
                if (interval->physical) {
                    std::optional<std::int64_t> node;
                    *initial = require(read_initial_shells(
                        catalog, *matched, std::array{patch},
                        {limits.plate.each, limits.plate.actions, limits.preparation.trace}, budget,
                        node, stop));
                } else {
                    initial->fields.push_back(require(structure::initial_increment(
                        patch, structure::PgPolynomialField{}, structure::PgPolynomialField{},
                        limits.preparation.trace, stop)));
                }
            }
            poll();
            return StaticInput(std::move(catalog), std::move(plate), std::move(numerics),
                               std::move(matched), validated);
        }
    } catch (const numeric::Failure& failure) {
        return std::unexpected(failure);
    } catch (reference_detail::Stop failure) {
        return std::unexpected(numeric::Failure{failure.code, "static.files"});
    } catch (numeric::Code code) {
        return std::unexpected(numeric::Failure{code, "static.quotas"});
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "static.input"});
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "static.input"});
    } catch (...) {
        return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "static.input"});
    }
    static numeric::Result<PrescribedInput> transient(std::span<const std::byte> case_bytes,
                                                      std::span<const std::byte> si_bytes,
                                                      const StaticInputLimits& limits,
                                                      const std::stop_token& stop,
                                                      const speed_detail::Point* point) noexcept {
        InitialInterval interval{};
        InitialShellInput fields;
        auto result = run(
            [&](Envelope kind, std::uint64_t, DocumentBudget&) {
                return kind == Envelope::Case ? case_bytes : si_bytes;
            },
            limits, stop, static_cast<const ReferenceInput*>(nullptr), &interval, &fields, point);
        if (!result)
            return std::unexpected(result.error());
        return PrescribedInput{std::move(*result), std::move(interval), std::move(fields)};
    }
    template <bool Flutter = false, class Parent>
    static numeric::Result<Prepared<Parent, Flutter>>
    files(const Parent&, const std::filesystem::path&, const StaticFileLimits&,
          const std::stop_token&, InitialInterval* = nullptr, InitialShellInput* = nullptr,
          const speed_detail::Point* = nullptr) noexcept;
};
} // namespace static_detail

numeric::Result<StaticInput> prepare_static_input(std::span<const std::byte> case_bytes,
                                                  std::span<const std::byte> si_bytes,
                                                  const StaticInputLimits& limits,
                                                  const std::stop_token& stop) noexcept {
    return static_detail::Preparation::run(
        [&](Envelope kind, std::uint64_t, DocumentBudget&) {
            return kind == Envelope::Case ? case_bytes : si_bytes;
        },
        limits, stop);
}

numeric::Result<PrescribedInput> prepare_prescribed_input(std::span<const std::byte> case_bytes,
                                                          std::span<const std::byte> si_bytes,
                                                          const StaticInputLimits& limits,
                                                          const std::stop_token& stop) noexcept {
    return static_detail::Preparation::transient(case_bytes, si_bytes, limits, stop, nullptr);
}
numeric::Result<PrescribedInput> speed_detail::prepare(std::span<const std::byte> source,
                                                       std::span<const std::byte> si,
                                                       const StaticInputLimits& limits,
                                                       const Point& point,
                                                       const std::stop_token& stop) noexcept {
    return static_detail::Preparation::transient(source, si, limits, stop, &point);
}
namespace {
using namespace reference_detail;
void debit_path(U& paths, const std::filesystem::path& path) {
    constexpr auto width = sizeof(std::filesystem::path::value_type);
    const auto units = path.native().size();
    admit(units <= paths / width);
    debit(paths, units * width);
}
struct Request {
    Origin origin;
    Info before{};
    std::vector<std::byte> bytes;
    void pin(const std::filesystem::path& path, const std::optional<NativeId>& model,
             DocumentBudget& budget, const std::stop_token& stop) {
        before = pin_manifest(path, origin, budget, stop);
        reference_detail::require(!model || *model != before.identity, Why::Duplicate);
    }
    std::span<const std::byte> read(U cap, const StaticFileLimits& limits, FileLimits total,
                                    DocumentBudget& budget, const std::stop_token& stop) {
        admit(before.length <= cap);
        snapshot(origin.manifest, before, limits.si_file, total, budget, stop, bytes, nullptr);
        return bytes;
    }
};
} // namespace

numeric::Result<StaticInput> prepare_static_files(const std::filesystem::path& case_path,
                                                  const std::filesystem::path& si_path,
                                                  const StaticFileLimits& limits,
                                                  const std::stop_token& stop) noexcept {
    Origin model;
    Request request;
    auto total = limits.total;
    return static_detail::Preparation::run(
        [&](Envelope kind, U cap, DocumentBudget& budget) -> std::span<const std::byte> {
            if (kind == Envelope::Case) {
                auto paths = limits.path_bytes;
                debit_path(paths, case_path);
                debit_path(paths, si_path);
                // Pin both identities before reading either document.
                const auto first = pin_manifest(case_path, model, budget, stop);
                request.pin(si_path, model.identity, budget, stop);
                admit(first.length <= cap);
                snapshot(model.manifest, first, limits.case_file, total, budget, stop,
                         request.bytes, nullptr);
                return request.bytes;
            }
            return request.read(cap, limits, total, budget, stop);
        },
        limits.input, stop);
}

template <bool Flutter, class Parent>
numeric::Result<static_detail::Preparation::Prepared<Parent, Flutter>>
static_detail::Preparation::files(const Parent& parent, const std::filesystem::path& si_path,
                                  const StaticFileLimits& limits, const std::stop_token& stop,
                                  InitialInterval* interval, InitialShellInput* fields,
                                  const speed_detail::Point* point) noexcept {
    Request request;
    const auto& source = [&]() -> const ReferenceInput& {
        if constexpr (std::is_same_v<Parent, CheckedCase>)
            return parent.input();
        else
            return parent;
    }();
    return run<Flutter>(
        [&](Envelope, U cap, DocumentBudget& budget) {
            auto paths = limits.path_bytes;
            debit_path(paths, si_path);
            request.pin(si_path, source.origin_->identity, budget, stop);
            return request.read(cap, limits, limits.total, budget, stop);
        },
        limits.input, stop, &parent, interval, fields, point);
}

numeric::Result<StaticInput> prepare_static_files(const ReferenceInput& source,
                                                  const std::filesystem::path& si_path,
                                                  const StaticFileLimits& limits,
                                                  const std::stop_token& stop) noexcept {
    return static_detail::Preparation::files(source, si_path, limits, stop);
}
numeric::Result<PrescribedInput> prepare_prescribed_files(const ReferenceInput& source,
                                                          const std::filesystem::path& si_path,
                                                          const StaticFileLimits& limits,
                                                          const std::stop_token& stop) noexcept {
    InitialInterval interval{};
    InitialShellInput fields;
    auto result =
        static_detail::Preparation::files(source, si_path, limits, stop, &interval, &fields);
    if (!result)
        return std::unexpected(result.error());
    return PrescribedInput{std::move(*result), std::move(interval), std::move(fields)};
}
numeric::Result<TractionInput> prepare_traction_files(const CheckedCase& source,
                                                      const std::filesystem::path& si_path,
                                                      const StaticFileLimits& limits,
                                                      const std::stop_token& stop) noexcept {
    return static_detail::Preparation::files(source, si_path, limits, stop);
}
numeric::Result<FlutterSearch> prepare_flutter_search(const CheckedCase& source,
                                                      const std::filesystem::path& si_path,
                                                      const StaticFileLimits& limits,
                                                      const std::stop_token& stop) noexcept {
    return static_detail::Preparation::files<true>(source, si_path, limits, stop);
}
numeric::Result<StaticInput>
prepare_flutter_point(const CheckedCase& source, const std::filesystem::path& si,
                      const StaticFileLimits& limits, std::uint64_t branch, const Rational& speed,
                      const std::stop_token& stop, FlutterProgress progress) noexcept {
    if (progress.window()) {
        auto budget = progress.checkpoint_budget(stop);
        if (!budget)
            return std::unexpected(budget.error());
    }
    const speed_detail::Point point{speed, progress.start, progress.iterations, branch,
                                    progress.window()};
    return static_detail::Preparation::files(source.input(), si, limits, stop, nullptr, nullptr,
                                             &point);
}
numeric::Result<numeric::ExecutionBudget>
FlutterProgress::checkpoint_budget(const std::stop_token& stop) const noexcept {
    if (!saved_ || start != saved_->origin || iterations < saved_->cumulative.spent.iterations)
        return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "flutter.progress"));
    auto record = saved_->cumulative;
    record.spent.iterations = iterations;
    auto budget =
        numeric::ExecutionBudget::start(start, record.limit, record, saved_->available_nanoseconds);
    if (!budget)
        return std::unexpected(budget.error());
    auto check = budget->inspect(stop);
    if (!check)
        return std::unexpected(check.error());
    return budget;
}
} // namespace uvlas::io
