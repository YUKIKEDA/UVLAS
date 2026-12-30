#include "coupled/initial_storage.hpp"
#include "io/external_detail.hpp"
#include "io/input_quotas.hpp"
#include "io/reference_native.hpp"
#include "io/schema_detail.hpp"
#include "io/static_files.hpp"
#include "structure/pg_dictionary_plan.hpp"

#include <algorithm>
#include <limits>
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
void admit_interval(const FieldCatalog& catalog, const PlatePreparationLimits& limits) {
    using namespace external_detail;
    // Shape alone is enough. Do not materialize SI quantities just to reject
    // an unaffordable grid. The plate reader still validates all physical fields.
    const auto root = ExternalAccess::root(catalog);
    const auto model = field(root, "model");
    const auto geometry = array(model, "geometry");
    const auto surfaces = array(model, "aero_surfaces");
    supported(geometry.size() == 1 && surfaces.size() == 1);
    const auto pg = at(geometry, 0);
    supported(tag(pg) == "pg" && array(pg, "coefficients").size() == 0);
    const auto n = integer(field(pg, "n"));
    check(std::in_range<unsigned>(n));
    const auto axis = [&](Text name) {
        const auto count = array(at(surfaces, 0), name, 2).size() - 1;
        check(std::in_range<std::uint32_t>(count));
        return static_cast<std::uint64_t>(count);
    };
    const auto panels = axis("chord") * axis("span");
    const auto resources = field(root, "resources");
    const auto budget = integer(field(resources, "maximum_memory_bytes"));
    check(budget >= 0);
    const auto bytes = static_cast<std::uint64_t>(budget);
    const auto plan =
        require(structure::plan_dictionary(static_cast<unsigned>(n), 0, limits.dictionary));
    // Distinct phases. Before elimination, rank <= dictionary capacity (<= 933)
    // and the independent constraint count cannot exceed rank.
    const auto pivots = std::min(plan.columns, limits.chart.pivots);
    const auto structural = 3 * (plan.columns + pivots);
    if (plan.payload_bytes > bytes ||
        panels > std::numeric_limits<std::uint64_t>::max() - structural ||
        !coupled::j1::fits_initial_system(structural + panels, bytes))
        throw numeric::Failure{numeric::Code::ResourceExceeded, "interval.memory"};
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
    template <class Parent>
    using Prepared =
        std::conditional_t<std::is_same_v<Parent, CheckedCase>, TractionInput, StaticInput>;

    template <class Parent = ReferenceInput, class Acquire>
    static numeric::Result<Prepared<Parent>>
    run(Acquire acquire, const StaticInputLimits& limits, const std::stop_token& stop,
        const Parent* parent = nullptr, InitialInterval* interval = nullptr,
        InitialShellInput* initial = nullptr) noexcept try {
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
        if (interval) {
            poll();
            admit_interval(catalog, limits.preparation);
        }
        auto request = read(limits.si_id, Envelope::SiRequirements, si_limits);
        poll();
        const auto validated = std::chrono::steady_clock::now();
        std::optional<StaticPlateIssue> plate_issue;
        auto policy = [&](const StaticPlate& plate) {
            std::optional<std::int64_t> node;
            return require(read_static_numerics(catalog, plate, limits.plate.each.exact,
                                                limits.plate.actions, budget, stop, node));
        };
        if constexpr (std::is_same_v<Parent, CheckedCase>) {
            ExternalLimits external{limits.case_document, limits.catalog.token,
                                    limits.plate.each.exact, limits.plate.actions};
            auto plate =
                require(prepare_traction_plate(*parent, request, limits.plate, limits.preparation,
                                               external, budget, stop, plate_issue));
            auto numerics = policy(plate.local.input());
            poll();
            return TractionInput{std::move(plate), std::move(numerics), validated};
        } else {
            auto input = require(read_static_plate(catalog, request, limits.plate, budget, stop,
                                                   plate_issue, interval));
            auto numerics = policy(input);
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
    template <class Parent>
    static numeric::Result<Prepared<Parent>> files(const Parent&, const std::filesystem::path&,
                                                   const StaticFileLimits&, const std::stop_token&,
                                                   InitialInterval* = nullptr,
                                                   InitialShellInput* = nullptr) noexcept;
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
    InitialInterval interval{};
    InitialShellInput fields;
    auto result = static_detail::Preparation::run(
        [&](Envelope kind, std::uint64_t, DocumentBudget&) {
            return kind == Envelope::Case ? case_bytes : si_bytes;
        },
        limits, stop, static_cast<const ReferenceInput*>(nullptr), &interval, &fields);
    if (!result)
        return std::unexpected(result.error());
    return PrescribedInput{std::move(*result), std::move(interval), std::move(fields)};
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

template <class Parent>
numeric::Result<static_detail::Preparation::Prepared<Parent>>
static_detail::Preparation::files(const Parent& parent, const std::filesystem::path& si_path,
                                  const StaticFileLimits& limits, const std::stop_token& stop,
                                  InitialInterval* interval, InitialShellInput* fields) noexcept {
    Request request;
    const auto& source = [&]() -> const ReferenceInput& {
        if constexpr (std::is_same_v<Parent, CheckedCase>)
            return parent.input();
        else
            return parent;
    }();
    return run(
        [&](Envelope, U cap, DocumentBudget& budget) {
            auto paths = limits.path_bytes;
            debit_path(paths, si_path);
            request.pin(si_path, source.origin_->identity, budget, stop);
            return request.read(cap, limits, limits.total, budget, stop);
        },
        limits.input, stop, &parent, interval, fields);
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
} // namespace uvlas::io
