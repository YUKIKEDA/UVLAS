#include "si_catalog_preview.hpp"

#include "result_documents.hpp"
#include "schema_identity.hpp"
#include "si_catalog_path.hpp"

#include <algorithm>
#include <iostream>

#if defined(_WIN32)
#include <cstdio>
#include <fcntl.h>
#include <io.h>
#endif

namespace uvlas::app {
core::Result<core::PlannedBuffer<char>> si_catalog_preview(const ValidatedCase& input,
                                                           std::uint64_t maximum_bytes,
                                                           const std::stop_token& stop) noexcept {
    constexpr auto op = core::Operation::PrepareModel;
    if (stop.stop_requested())
        return std::unexpected(core::Failure{core::FailureCode::Cancelled, op});
    const auto source = input.input.view();
    if (!source)
        return std::unexpected(source.error());
    const auto identity = source->schema.identity();
    if (!identity || !io::detail::same_identity(*identity, input.identity))
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, op});
    core::ResourcePlan plan{si_host_bytes};
    const auto limits = si_host_limits(stop);
    const auto catalog = io::make_si_catalog(source->schema, limits, plan, nullptr);
    if (!catalog)
        return std::unexpected(catalog.error());
    const auto work = limits.get(io::SiQuota::Work);
    const auto report = catalog->memory_report();
    if (!work || !report || report->work > *work)
        return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded, op});
    return io::detail::write_si_catalog(*catalog, std::min(maximum_bytes, si_host_output_bytes),
                                        *work - report->work, plan, stop);
}

int print_si_catalog(const std::filesystem::path& path, std::uint64_t maximum_bytes,
                     const CliReadControl& control) {
    const auto reject = [](const core::Failure& failure, std::string_view stage) {
        using io::detail::FailedResultExit;
        std::cerr << "si-catalog: " << stage << '\n';
        if (failure.code == core::FailureCode::ResourceExceeded)
            return static_cast<int>(FailedResultExit::Resources);
        if (failure.code == core::FailureCode::Cancelled)
            return static_cast<int>(FailedResultExit::Interrupted);
        return static_cast<int>(FailedResultExit::Input);
    };
    const auto input = validate_case_file(path, control.stop);
    const auto cancelled = [] {
        std::cerr << "si-catalog: inventory interrupted\n";
        return static_cast<int>(io::detail::FailedResultExit::Interrupted);
    };
    if (!input) {
        if (control.interrupted())
            return cancelled();
        return reject(input.error().failure, case_diagnostic(input.error()));
    }
    const auto result = si_catalog_preview(*input, maximum_bytes, control.stop);
    if (control.interrupted())
        return cancelled();
    if (!result)
        return reject(result.error(), "cannot build SI inventory");
#if defined(_WIN32)
    if (_setmode(_fileno(stdout), _O_BINARY) == -1)
        return 1;
#endif
    std::cout << std::string_view{result->values().data(), result->size()} << std::flush;
    return std::cout ? 0 : 1;
}
} // namespace uvlas::app
