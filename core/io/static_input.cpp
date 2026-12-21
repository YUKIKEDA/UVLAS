#include "io/static_input.hpp"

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
numeric::Result<StaticInput> prepare_static_input(std::span<const std::byte> case_bytes,
                                                  std::span<const std::byte> si_bytes,
                                                  const StaticInputLimits& limits,
                                                  const std::stop_token& stop) noexcept try {
    const auto poll = [&] {
        if (stop.stop_requested())
            throw numeric::Failure{numeric::Code::Cancelled, "static.input"};
    };
    DocumentBudget budget{limits.document_bytes};
    auto read = [&](std::span<const std::byte> bytes, SourceId source, Envelope kind,
                    InputLimits policy) {
        poll();
        std::optional<InputDiagnostic> diag;
        return require(read_document(bytes, source, kind, policy, budget, diag));
    };
    auto catalog = [&] {
        auto document = read(case_bytes, limits.case_id, Envelope::Case, limits.case_document);
        std::optional<CatalogIssue> issue;
        return require(catalog_fields(document, limits.catalog, budget, stop, issue));
    }();
    if (!catalog.files().empty())
        return std::unexpected(numeric::Failure{numeric::Code::Unsupported, "static.external"});
    auto request = read(si_bytes, limits.si_id, Envelope::SiRequirements, limits.si_document);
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
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "static.input"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "static.input"});
}
} // namespace uvlas::io
