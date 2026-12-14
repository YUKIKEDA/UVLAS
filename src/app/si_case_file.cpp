#include "si_case_file.hpp"

#include "si_host_limits.hpp"

#include <algorithm>

namespace uvlas::app {
namespace {
using Code = core::FailureCode;
constexpr auto operation = core::Operation::PrepareModel;

io::InputLimits limits(const io::schema::InputQuotas& q) noexcept {
    const auto cap = [](const auto& value, std::uint64_t host) {
        return std::min(value.unsigned_value(), host);
    };
    return {cap(q.maximum_source_bytes, case_manifest_max_bytes),
            cap(q.maximum_depth, case_manifest_max_depth),
            cap(q.maximum_nodes, case_manifest_max_nodes),
            cap(q.maximum_members, case_manifest_max_nodes),
            cap(q.maximum_decoded_string_bytes, case_manifest_max_string_bytes),
            cap(q.maximum_decimal_token_bytes, case_manifest_max_number_bytes),
            cap(q.maximum_total_text_bytes, case_manifest_max_bytes),
            {io::ParserAllocationMode::EstimateAdmission, si_host_bytes}};
}

core::Result<io::detail::ReferenceFileSnapshot> read_file(const std::filesystem::path& file,
                                                          std::uint64_t maximum,
                                                          core::ResourcePlan& memory,
                                                          const std::stop_token& stop) {
#if defined(_WIN32) || defined(__linux__)
    using namespace io::detail;
    if (file.empty() || file.native().find(std::filesystem::path::value_type{}) !=
                            std::filesystem::path::string_type::npos)
        return std::unexpected(core::Failure{Code::InvalidInput, operation});
    const auto leaf = file.filename().u8string();
    const std::string_view name{reinterpret_cast<const char*>(leaf.data()), leaf.size()};
    const auto path = normalize_reference_path(name, {si_host_path_bytes, si_host_path_bytes, 1},
                                               memory, stop, nullptr);
    if (!path)
        return std::unexpected(path.error());
    const auto root = ReadRoot::open(
        file.has_parent_path() ? file.parent_path() : std::filesystem::path{"."}, stop);
    if (!root)
        return std::unexpected(root.error());
    auto reader = root->open_file(*path, memory, stop, nullptr);
    if (!reader)
        return std::unexpected(reader.error());
    return read_manifest_file(*reader, {maximum, maximum + 1, 4096, maximum}, memory, stop,
                              nullptr);
#else
    return std::unexpected(core::Failure{Code::Unsupported, operation});
#endif
}
} // namespace

core::Result<io::SiCase> convert_case_with_requirements(const ValidatedCase& input,
                                                        const std::filesystem::path& path,
                                                        core::ResourcePlan& memory,
                                                        const std::stop_token& stop,
                                                        io::detail::SiDocumentDiagnostic& document,
                                                        io::SiDiagnostic& numeric) noexcept {
    numeric.reset();
    document = {};
    return core::guard_entry(operation, Code::InvalidInput, {}, [&]() -> core::Result<io::SiCase> {
        if (stop.stop_requested())
            return std::unexpected(core::Failure{Code::Cancelled, operation});
        const auto view = input.input.view();
        if (!view)
            return std::unexpected(view.error());
        const auto root = view->schema.root();
        if (!root)
            return std::unexpected(root.error());
        const auto resources = root->resources.record();
        if (memory.byte_limit() >
            std::min(si_host_bytes, resources.maximum_memory_bytes.unsigned_value()))
            return std::unexpected(core::Failure{Code::ResourceExceeded, operation});
        const auto quotas = limits(resources.input.record());
        const auto file = read_file(path, quotas.maximum_source_bytes, memory, stop);
        if (!file)
            return std::unexpected(file.error());
        const auto payload = file->view();
        if (!payload)
            return std::unexpected(core::Failure{Code::InvalidInput, operation});
        const auto policy = si_host_limits(stop);
        const auto catalog = io::make_si_catalog(view->schema, policy, memory, &numeric);
        if (!catalog)
            return std::unexpected(catalog.error());
        const auto request = io::detail::read_si_requirements_document(
            payload->bytes, *catalog, quotas, policy, memory, document, numeric);
        if (!request)
            return std::unexpected(request.error());
        return io::convert_case_to_si(view->schema, *catalog, *request, policy, memory, &numeric);
    });
}
} // namespace uvlas::app
