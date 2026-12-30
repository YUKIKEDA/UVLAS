#include "app/prepare.hpp"

#include "app/catalog.hpp"
#include "app/static_output.hpp"
#include "io/external_detail.hpp"
#include "io/static_files.hpp"
#include "io/traction_execution.hpp"

#include <limits>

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

std::uint64_t case_memory_limit(const io::CheckedCase& checked) {
    using namespace io::schema_detail;
    const auto root = ExternalAccess::root(checked.input().catalog());
    const auto bytes = integer(field(field(root, "resources"), "maximum_memory_bytes"));
    check(bytes >= 0);
    return static_cast<std::uint64_t>(bytes);
}
void include_input(numeric::LimbBudget& limbs, const io::CheckedCase& checked) {
    // The pinned Boost fixed-width Karatsuba path requests a single
    // scratch of 5*max(a,b) words plus up to a+b temporary result words.
    // The plate, transform and rank backends use at most 8192 bits and
    // execute serially. Keep the full allowance throughout the run.
    constexpr std::uint64_t fixed_bits = 8192;
    limbs.borrow(7 * (fixed_bits / 8));
    const auto include = [&](const numeric::ExactBackend& z) {
        if (z.capacity() > numeric::ExactBackend::internal_limb_count) {
            constexpr auto word = sizeof(boost::multiprecision::limb_type);
            if (z.capacity() >= std::numeric_limits<std::uint64_t>::max() / word)
                throw std::bad_alloc{};
            limbs.borrow((z.capacity() + 1) * word);
        }
    };
    for (const auto& file : checked.documents())
        for (const auto& row : file.components())
            for (const auto* q : {&row.value, &row.uncertainty}) {
                include(q->backend().num());
                include(q->backend().denom());
            }
}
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
    if (tag(analysis) == "static" && tag(analysis, "physics") == "structural") {
        const auto limit = case_memory_limit(source);
        numeric::ArrayBudget arrays(limit, source.acquisition_bytes());
        numeric::LimbBudget limbs(limit);
        include_input(limbs, source);
        auto model = io::prepare_traction_files(source, si, files, stop);
        if (!model)
            return std::unexpected(model.error());
        return certify(model->plate.local, model->numerics, stop);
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
    const io::Rational width(1, numeric::ExactInteger(1) << 80);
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
} // namespace
numeric::Result<std::string> run_static(const io::CheckedCase& checked,
                                        const std::filesystem::path& si,
                                        std::optional<std::string_view> seconds, unsigned intervals,
                                        const std::stop_token& stop) noexcept try {
    const auto& source = checked.input();
    auto origin = source.check_origin(io::CaseUse::Run);
    if (!origin)
        return std::unexpected(origin.error());
    const auto analysis = io::schema_detail::field(
        io::schema_detail::ExternalAccess::root(source.catalog()), "analysis");
    if (io::schema_detail::tag(analysis) == "static" &&
        io::schema_detail::tag(analysis, "physics") == "structural") {
        if (seconds)
            return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "run.no_wake"));
        auto destination = static_destination(source);
        if (!destination)
            return std::unexpected(destination.error());
        const auto limit = case_memory_limit(checked);
        numeric::ArrayBudget arrays(limit, checked.acquisition_bytes());
        numeric::LimbBudget limbs(limit);
        include_input(limbs, checked);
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
    auto destination = static_destination(source);
    if (!destination)
        return std::unexpected(destination.error());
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
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "run.alloc"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "run.input"));
}
numeric::Result<std::string> run_static(const std::filesystem::path& path,
                                        const std::filesystem::path& si,
                                        std::optional<std::string_view> seconds, unsigned intervals,
                                        const std::stop_token& stop) noexcept {
    auto source = load_case(path, stop);
    if (!source)
        return std::unexpected(source.error());
    return run_static(*source, si, seconds, intervals, stop);
}
} // namespace uvlas::app
