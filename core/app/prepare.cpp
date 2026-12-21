#include "app/prepare.hpp"

#include "app/catalog.hpp"
#include "io/static_files.hpp"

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

numeric::Result<void> certify(numeric::Result<io::StaticInput> model,
                              const std::stop_token& stop) noexcept {
    if (!model)
        return std::unexpected(model.error());
    const auto& policy = model->numerics();
    const auto proof = structure::shell::PlateIntegration::prepare(
        model->plate().trial(), policy.primary, policy.independent, basis.factor_bits,
        {trace, trace, policy.maximum_subdivisions}, trace, stop);
    if (!proof)
        return std::unexpected(proof.error());
    return {};
}
} // namespace
numeric::Result<void> prepare(const std::filesystem::path& path, const std::filesystem::path& si,
                              const std::stop_token& stop) noexcept {
    return certify(io::prepare_static_files(path, si, files, stop), stop);
}
numeric::Result<void> prepare(const io::ReferenceInput& source, const std::filesystem::path& si,
                              const std::stop_token& stop) noexcept {
    return certify(io::prepare_static_files(source, si, files, stop), stop);
}
} // namespace uvlas::app
