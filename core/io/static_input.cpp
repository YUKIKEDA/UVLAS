#include "io/reference_native.hpp"
#include "io/schema_detail.hpp"
#include "io/static_files.hpp"

#include <algorithm>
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
                         StaticNumerics&& numerics,
                         std::chrono::steady_clock::time_point validated_at) noexcept
    : catalog_(std::move(catalog)),
      plate_(std::move(plate)),
      numerics_(std::move(numerics)),
      validated_at_(validated_at) {}
namespace static_detail {
namespace {
// The host limits govern the first parse. Only a checked Case may tighten
// them. Do not apply the Case host cap to the independent SI host cap.
InputLimits apply_quotas(const InputDocument& document, InputLimits si) {
    using namespace schema_detail;
    auto input = field(field(*document.root(), "resources"), "input");
    const auto get = [&](Text name) {
        auto value = integer(field(input, name));
        check(value >= 0);
        return static_cast<std::uint64_t>(value);
    };
    const InputLimits q{get("maximum_source_bytes"),
                        get("maximum_depth"),
                        get("maximum_nodes"),
                        get("maximum_members"),
                        get("maximum_decoded_string_bytes"),
                        get("maximum_decimal_token_bytes"),
                        get("maximum_total_text_bytes"),
                        si.mode,
                        si.parser_bytes};
    admit(document.within_quotas(q));
    return {std::min(si.source, q.source),
            std::min(si.depth, q.depth),
            std::min(si.nodes, q.nodes),
            std::min(si.members, q.members),
            std::min(si.string_bytes, q.string_bytes),
            std::min(si.decimal_bytes, q.decimal_bytes),
            std::min(si.text_bytes, q.text_bytes),
            si.mode,
            si.parser_bytes};
}
} // namespace
class Preparation {
public:
    template <class Acquire>
    static numeric::Result<StaticInput> run(Acquire acquire, const StaticInputLimits& limits,
                                            const std::stop_token& stop,
                                            const ReferenceInput* source = nullptr) noexcept try {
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
            si_limits = apply_quotas(document, si_limits);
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
        if (!catalog.files().empty())
            return std::unexpected(numeric::Failure{numeric::Code::Unsupported, "static.external"});
        auto request = read(limits.si_id, Envelope::SiRequirements, si_limits);
        poll();
        const auto validated = std::chrono::steady_clock::now();
        std::optional<StaticPlateIssue> plate_issue;
        auto input =
            require(read_static_plate(catalog, request, limits.plate, budget, stop, plate_issue));
        std::optional<std::int64_t> node;
        auto numerics = require(read_static_numerics(catalog, input, limits.plate.each.exact,
                                                     limits.plate.actions, budget, stop, node));
        auto plate = require(prepare_static_plate(std::move(input), limits.preparation, stop));
        poll();
        return StaticInput(std::move(catalog), std::move(plate), std::move(numerics), validated);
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
    static numeric::Result<StaticInput> files(const ReferenceInput&, const std::filesystem::path&,
                                              const StaticFileLimits&,
                                              const std::stop_token&) noexcept;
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

numeric::Result<StaticInput> static_detail::Preparation::files(
    const ReferenceInput& source, const std::filesystem::path& si_path,
    const StaticFileLimits& limits, const std::stop_token& stop) noexcept {
    Request request;
    return run(
        [&](Envelope, U cap, DocumentBudget& budget) {
            auto paths = limits.path_bytes;
            debit_path(paths, si_path);
            request.pin(si_path, source.origin_->identity, budget, stop);
            return request.read(cap, limits, limits.total, budget, stop);
        },
        limits.input, stop, &source);
}

numeric::Result<StaticInput> prepare_static_files(const ReferenceInput& source,
                                                  const std::filesystem::path& si_path,
                                                  const StaticFileLimits& limits,
                                                  const std::stop_token& stop) noexcept {
    return static_detail::Preparation::files(source, si_path, limits, stop);
}
} // namespace uvlas::io
