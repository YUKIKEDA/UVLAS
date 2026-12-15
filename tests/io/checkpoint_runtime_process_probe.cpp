#include "checkpoint_build_record.hpp"
#include "checkpoint_dense_residual_execution.hpp"
#include "checkpoint_directory.hpp"
#include "checkpoint_runtime_images.hpp"
#include "checkpoint_thread_controls.hpp"
#include "coupling/checkpoint_execution_environment.hpp"
#include "source_digest.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <exception>
#include <filesystem>
#include <iostream>
#include <limits>
#include <span>
#include <string_view>
#include <thread>
#include <utility>
#include <uvlas/core/build_info.hpp>
#include <uvlas/numerics/dense_solve.hpp>
#include <uvlas/numerics/linear_solve.hpp>
#include <variant>

#if defined(_M_X64) || defined(__x86_64__)
#include <xmmintrin.h>
#endif

#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
#include <dlfcn.h>
#endif

#ifdef UVLAS_RUNTIME_PROCESS_DLL
#define UVLAS_RUNTIME_PROCESS_ENTRY                                                                \
    extern "C" __declspec(dllexport) int run_checkpoint_runtime_process
#else
#define UVLAS_RUNTIME_PROCESS_ENTRY int main
#endif

#if (defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)) ||                           \
    (defined(_WIN32) && defined(_MSC_VER) && defined(_M_X64))
namespace {
using namespace uvlas;
namespace cp = io::detail;

constexpr cp::CheckpointRuntimeImageLimits runtime_limits{256, 128ULL * 1024 * 1024};
const cp::CheckpointManifestLimits manifest_limits{
    {8192, 8, 256, 128, 64, 32, 4096, {io::ParserAllocationMode::EstimateAdmission, 4'000'000}},
    {4, 1024},
    8,
    2048};
constexpr cp::CheckpointPublicationLimits publication_limits{8, 8192, 16'384};
constexpr cp::CheckpointDirectoryLimits directory_limits{{8192, 8193, 16, 8192}, 16};
constexpr cp::CheckpointFingerprints fingerprints{};
constexpr auto resource_bytes = 12'000'000;

int failed(std::string_view stage, const core::Failure& failure) {
    std::cerr << stage << " failed (" << static_cast<int>(failure.code) << ")\n";
    return 1;
}

enum class ThreadControls : std::uint8_t { Default, RoundUp, FlushOutputs, ZeroInputs };

struct RestoreMxcsr {
    unsigned value = _mm_getcsr();

    ~RestoreMxcsr() {
        _mm_setcsr(value);
    }
};

/// Confirm the effect on a binary64 operation independently of the production observer.
std::uint64_t binary64_witness(ThreadControls controls) noexcept {
    switch (controls) {
    case ThreadControls::RoundUp: {
        const volatile double one = 1.0, half_ulp = 0x1p-53;
        return std::bit_cast<std::uint64_t>(one + half_ulp);
    }
    case ThreadControls::FlushOutputs: {
        const volatile double normal = std::numeric_limits<double>::min(), half = 0.5;
        return std::bit_cast<std::uint64_t>(normal * half);
    }
    case ThreadControls::ZeroInputs: {
        const volatile double subnormal = std::numeric_limits<double>::denorm_min();
        const volatile double scale = 0x1p1023;
        return std::bit_cast<std::uint64_t>(subnormal * scale);
    }
    case ThreadControls::Default:
        return 0;
    }
    return 0;
}

bool change_worker_control(ThreadControls controls, unsigned original) noexcept {
    switch (controls) {
    case ThreadControls::Default:
        return true;
    case ThreadControls::RoundUp:
        if (binary64_witness(controls) != 0x3ff0'0000'0000'0000ULL)
            return false;
        _mm_setcsr(original | _MM_ROUND_UP);
        return binary64_witness(controls) == 0x3ff0'0000'0000'0001ULL;
    case ThreadControls::FlushOutputs:
        if (binary64_witness(controls) != 0x0008'0000'0000'0000ULL)
            return false;
        _mm_setcsr(original | _MM_FLUSH_ZERO_ON);
        return binary64_witness(controls) == 0;
    case ThreadControls::ZeroInputs:
        if (binary64_witness(controls) != 0x3cc0'0000'0000'0000ULL)
            return false;
        _mm_setcsr(original | 0x0040U);
        return binary64_witness(controls) == 0;
    }
    return false;
}

template <class Action>
int on_worker(Action action) {
    int result = 1;
    std::exception_ptr failure;
    {
        const std::jthread worker{[&] {
            try {
                result = action();
            } catch (...) {
                failure = std::current_exception();
            }
        }};
    }
    if (failure)
        std::rethrow_exception(failure);
    return result;
}

#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
bool names_loaded_libc(std::span<const std::uint64_t> words) {
    constexpr std::size_t self_digest = 1;
    constexpr std::size_t libc_digest = 6;
    constexpr std::size_t digest_words = 4;
    constexpr std::size_t libc_offset = 10;

    auto* library = dlopen("libc.so.6", RTLD_NOW | RTLD_NOLOAD);
    if (library == nullptr)
        return false;
    const auto* function = dlsym(library, "gnu_get_libc_version");
    Dl_info provider{};
    const auto found = function != nullptr && dladdr(function, &provider) != 0;
    const auto address = reinterpret_cast<std::uintptr_t>(function);
    const auto base = reinterpret_cast<std::uintptr_t>(provider.dli_fbase);
    const auto closed = dlclose(library);
    return found && address >= base && closed == 0 && words[libc_offset] == address - base &&
           !std::ranges::equal(words.subspan(self_digest, digest_words),
                               words.subspan(libc_digest, digest_words));
}
#endif

namespace numerics = uvlas::numerics;
namespace linear = numerics::linear;

class NoConsumerChecks final : public linear::ConsumerEvaluator<double> {
public:
    [[nodiscard]] numerics::SupportedPrecision supported_precision() const noexcept override {
        return numerics::SupportedPrecision::Binary64AndTwoWord;
    }

    [[nodiscard]] core::Result<core::ErrorCertificate>
    assess(const numerics::PrecisionBuffer<double>&, const numerics::PrecisionBuffer<double>&,
           const linear::Context&, const linear::ConsumerCheck& check,
           core::CertificateContext context) const override {
        return core::ErrorCertificate::unevaluated(context, check.budget);
    }
};

core::Result<linear::DenseResidualExecution> solve_dense_worker_ranges(unsigned workers,
                                                                       core::ResourcePlan& plan) {
    constexpr auto operation = core::Operation::SolveLinear;
    constexpr linear::Context context{
        {core::ModelFingerprint{}, core::ModelGeneration{1}, core::GeometryGeneration{2},
         core::ChartGeneration{3}, core::SparsityGeneration{4}, core::NumericalGeneration{5},
         core::ScaleGeneration{6}, core::PrecisionGeneration{7}, core::Precision::Binary64,
         core::WakePolicyGeneration{8}, core::TimeIntervalGeneration{9},
         core::BackendGeneration{10}},
        core::TrialId{11},
        core::ScopeId{12},
        core::ScopeId{13},
        0.25};
    // Column-major coefficients. The exact solution (2, 3, 5) is independent of the solve.
    constexpr std::array coefficients{2., 0., 0., 1., 4., 0., 0., 1., 8.};
    constexpr std::array loading{7., 17., 40.};
    constexpr std::array<linear::UnitDimensions, 3> units{};
    constexpr std::array magnitudes{1., 1., 1.};
    const linear::Scales scales{magnitudes, magnitudes, units, units, context};
    const auto a = numerics::DenseMatrix<double>::copy({3, 3, 3}, coefficients, plan, operation);
    if (!a)
        return std::unexpected(a.error());
    auto b = numerics::DenseMatrix<double>::copy({3, 1, 3}, loading, plan, operation);
    if (!b)
        return std::unexpected(b.error());
    const auto rhs =
        numerics::PrecisionBuffer<double>::binary64(std::move(*b), core::NumericalGeneration{30});
    if (!rhs)
        return std::unexpected(rhs.error());
    const auto op = linear::DenseOperator{*a, context};
    linear::Limits limits{3, 1, 0, 5, linear::EstimateAdmission{1'000'000}};
    limits.dense_residual_workers = workers;
    auto prepared = linear::DensePrepared::prepare(op, scales, limits, plan);
    if (!prepared)
        return std::unexpected(prepared.error());
    const NoConsumerChecks evaluator;
    const linear::Precision<double> precision{
        linear::RetainedPrecision{core::NumericalGeneration{31}}, {}, evaluator};
    const linear::Accuracy accuracy{
        linear::Norm::Infinity, 1e-12, 0, 1e-12, core::ObservationId{20}, core::ObservationId{21}};
    const auto solved =
        linear::solve_linear(op, linear::Rhs{*rhs, context, core::RhsGeneration{40}}, scales,
                             precision, accuracy, limits, *prepared, plan);
    if (!solved)
        return std::unexpected(solved.error());
    constexpr std::array expected{2., 3., 5.};
    const auto* retained = std::get_if<numerics::Binary64<double>>(&solved->values().storage());
    const auto observed = solved->dense_residual_execution();
    if (!retained || !std::ranges::equal(retained->values.values(), expected) || !observed ||
        observed->workers().size() != workers)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    constexpr std::array three_workers{core::Index{0}, core::Index{1}, core::Index{2},
                                       core::Index{3}};
    constexpr std::array two_workers{core::Index{0}, core::Index{2}, core::Index{3}};
    const auto boundaries = workers == 3 ? std::span<const core::Index>{three_workers}
                                         : std::span<const core::Index>{two_workers};
    for (std::size_t index = 0; index < workers; ++index) {
        const auto& worker = observed->workers()[index];
        if (worker.first_row != boundaries[index] ||
            worker.after_last_row != boundaries[index + 1] ||
            !worker.controls.supports_error_free_arithmetic())
            return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    }
    return *observed;
}

int save(const std::filesystem::path& path) {
    core::ResourcePlan plan{resource_bytes};
    const auto environment = coupling::detail::capture_checkpoint_process_environment(
        runtime_limits, manifest_limits.chunk, plan, {});
    if (!environment)
        return failed("process environment capture", environment.error());
    const auto& live = environment->images;
    const auto& thread = environment->caller;
    const auto& build = environment->build;
    const auto workers = solve_dense_worker_ranges(3, plan);
    if (!workers)
        return failed("solved residual worker capture", workers.error());
    const auto dense =
        cp::encode_checkpoint_dense_residual_execution(*workers, manifest_limits.chunk, plan, {});
    if (!dense)
        return failed("solved residual worker serialization", dense.error());
    const auto publish = [&](std::uint64_t number, const cp::CheckpointChunk& chunk,
                             const cp::CheckpointChunk& controls,
                             const cp::CheckpointChunk& residual,
                             const cp::CheckpointChunk& metadata) {
        const std::array records{
            cp::NamedCheckpointChunk{cp::checkpoint_build_record_name, metadata},
            cp::NamedCheckpointChunk{cp::checkpoint_runtime_images_name, chunk},
            cp::NamedCheckpointChunk{cp::checkpoint_thread_controls_name, controls},
            cp::NamedCheckpointChunk{cp::checkpoint_dense_residual_execution_name, residual}};
        return cp::save_checkpoint_directory(path, number, records, fingerprints, manifest_limits,
                                             publication_limits, plan, {});
    };
    if (const auto saved = publish(1, live, thread, *dense, build); !saved)
        return failed("live record publication", saved.error());

    const std::array missing{cp::NamedCheckpointChunk{cp::checkpoint_build_record_name, build},
                             cp::NamedCheckpointChunk{cp::checkpoint_runtime_images_name, live},
                             cp::NamedCheckpointChunk{cp::checkpoint_thread_controls_name, thread}};
    if (const auto saved = cp::save_checkpoint_directory(
            path, 7, missing, fingerprints, manifest_limits, publication_limits, plan, {});
        !saved)
        return failed("missing worker publication", saved.error());
    const std::array extra{
        missing[0], missing[1], missing[2],
        cp::NamedCheckpointChunk{cp::checkpoint_dense_residual_execution_name, *dense},
        cp::NamedCheckpointChunk{cp::checkpoint_pg_gram_execution_name, *dense}};
    if (const auto saved = cp::save_checkpoint_directory(
            path, 8, extra, fingerprints, manifest_limits, publication_limits, plan, {});
        !saved)
        return failed("extra worker publication", saved.error());

    const auto decoded = live.decode(plan, {});
    if (!decoded)
        return failed("live record decode", decoded.error());
    const auto* words = std::get_if<core::PlannedBuffer<std::uint64_t>>(&*decoded);
    std::array<std::uint64_t, 26> changed{};
    if (!words || words->size() != changed.size()) {
        std::cerr << "Unexpected runtime image record shape\n";
        return 1;
    }
#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
    if (!names_loaded_libc(words->values())) {
        std::cerr << "The libc role differs from the loaded provider\n";
        return 1;
    }
#endif
    std::ranges::copy(words->values(), changed.begin());
    // Change only the UVLAS role's relative position; publish a new valid envelope.
    changed[5] ^= 1;
    constexpr std::array<core::Index, 1> shape{26};
    const auto alternate = cp::CheckpointChunk::encode(
        shape, std::span<const std::uint64_t>{changed}, manifest_limits.chunk, plan, {});
    if (!alternate)
        return failed("changed role encode", alternate.error());
    if (const auto saved = publish(2, *alternate, thread, *dense, build); !saved)
        return failed("changed role publication", saved.error());
    const RestoreMxcsr restore;
    if (!change_worker_control(ThreadControls::FlushOutputs, restore.value)) {
        std::cerr << "The saving worker could not flush binary64 outputs\n";
        return 1;
    }
    const auto changed_thread =
        cp::encode_checkpoint_thread_controls(manifest_limits.chunk, plan, {});
    if (!changed_thread)
        return failed("changed live worker control capture", changed_thread.error());
    if (const auto saved = publish(3, live, *changed_thread, *dense, build); !saved)
        return failed("changed worker publication", saved.error());

    // Keep the independent caller and image records intact. Deliberately change only the
    // saved second residual participant's FTZ bit and publish a new authenticated envelope.
    const auto decoded_dense = dense->decode(plan, {});
    if (!decoded_dense)
        return failed("dense worker record decode", decoded_dense.error());
    const auto* dense_words = std::get_if<core::PlannedBuffer<std::uint64_t>>(&*decoded_dense);
    constexpr std::size_t second_worker_ftz = 12;
    if (!dense_words || dense_words->size() != changed.size() ||
        dense_words->values()[second_worker_ftz] != 0)
        return 1;
    std::ranges::copy(dense_words->values(), changed.begin());
    changed[second_worker_ftz] = 1;
    const auto alternate_dense = cp::CheckpointChunk::encode(
        shape, std::span<const std::uint64_t>{changed}, manifest_limits.chunk, plan, {});
    if (!alternate_dense)
        return failed("changed residual worker encode", alternate_dense.error());
    if (const auto saved = publish(4, live, thread, *alternate_dense, build); !saved)
        return failed("changed residual worker publication", saved.error());
    // Independent oracle for the two x64 targets. Verify the bytes before mutating
    // just one configuration character, preserving the platform key and the image.
    static_assert(std::endian::native == std::endian::little);
    auto decoded_build = build.decode(plan, {});
    if (!decoded_build)
        return failed("build record decode", decoded_build.error());
    auto* build_words = std::get_if<core::PlannedBuffer<std::uint64_t>>(&*decoded_build);
    const auto original = build_info_json();
    if (!build_words || build_words->size() != 2 + (original.size() + 7) / 8)
        return 1;
    const auto metadata = build_words->values();
    const auto payload = std::as_writable_bytes(metadata.subspan(2));
    if (metadata[0] != 1 || metadata[1] != original.size() ||
        !std::ranges::equal(payload.first(original.size()), std::as_bytes(std::span{original})) ||
        !std::ranges::all_of(payload.subspan(original.size()),
                             [](auto b) { return b == std::byte{}; }))
        return 1;
    const auto rewrite_build = [&](std::uint64_t number) {
        const std::array build_shape{static_cast<core::Index>(metadata.size())};
        const auto modified = cp::CheckpointChunk::encode(
            build_shape, std::span<const std::uint64_t>{metadata}, manifest_limits.chunk, plan, {});
        return modified && publish(number, live, thread, *dense, *modified);
    };
    const auto field = original.find("\"configuration\"");
    const auto position = original.find(build_info().configuration, field);
    if (position == std::string::npos || position >= original.size())
        return 1;
    payload[position] ^= std::byte{1};
    if (!rewrite_build(5))
        return 1;
    payload[position] ^= std::byte{1};
    metadata[1] = std::numeric_limits<std::uint64_t>::max();
    if (!rewrite_build(6))
        return 1;
    return 0;
}

int verify(const std::filesystem::path& path, std::string_view manifest_hex,
           ThreadControls controls, unsigned residual_workers = 3,
           bool inspect_environment = false) {
    const auto manifest = cp::decode_source_digest(manifest_hex);
    if (!manifest) {
        std::cerr << "Expected a manifest SHA-256\n";
        return 1;
    }
    core::ResourcePlan plan{resource_bytes};
    const auto saved = cp::read_checkpoint_directory(
        path, io::SourceId{0}, fingerprints, manifest_limits, directory_limits, plan, {}, manifest);
    if (!saved)
        return failed("authenticated checkpoint read", saved.error());
    if (!inspect_environment) {
        const auto checked = cp::verify_checkpoint_runtime_images(*saved, runtime_limits, plan, {});
        if (!checked) {
            if (checked.error().code == core::FailureCode::CheckpointIncompatible) {
                std::cout << "Runtime images CheckpointIncompatible\n";
                return 6;
            }
            return failed("live runtime image verification", checked.error());
        }
        std::cout << "Runtime images match\n";
    }
    if (inspect_environment) {
        const auto actual = solve_dense_worker_ranges(residual_workers, plan);
        if (!actual)
            return failed("fresh environment solve", actual.error());
        const RestoreMxcsr restore;
        if (!change_worker_control(controls, restore.value))
            return 1;
        const auto verify_all = [&](core::ResourcePlan& budget, const std::stop_token& stop) {
            return coupling::detail::verify_checkpoint_execution_environment(
                *saved, {.residual = &*actual}, runtime_limits, manifest_limits.chunk, budget,
                stop);
        };
        core::ResourcePlan empty{0};
        if (saved->number == 1) {
            const auto denied = verify_all(empty, {});
            if (denied || denied.error().code != core::FailureCode::ResourceExceeded)
                return 1;
            const auto no_workers = coupling::detail::verify_checkpoint_execution_environment(
                *saved, {}, runtime_limits, manifest_limits.chunk, plan, {});
            if (no_workers || no_workers.error().code != core::FailureCode::InvalidInput)
                return 1;
        }
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 requires mutable request_stop().
        std::stop_source cancelled;
        cancelled.request_stop();
        const auto stopped = verify_all(empty, cancelled.get_token());
        if (stopped || stopped.error().code != core::FailureCode::Cancelled ||
            empty.allocated_bytes() != 0)
            return 1;
        const auto result = verify_all(plan, {});
        if (!result) {
            if (result.error().operation != core::Operation::Recover)
                return 1;
            if (result.error().code == core::FailureCode::CheckpointIncompatible) {
                std::cout << "Environment CheckpointIncompatible\n";
                return 6;
            }
            if (result.error().code == core::FailureCode::CheckpointCorrupt) {
                std::cout << "Environment CheckpointCorrupt\n";
                return 6;
            }
            return failed("execution environment verification", result.error());
        }
        std::cout << "Execution environment matches\n";
        return 0;
    }
    const RestoreMxcsr restore;
    if (!change_worker_control(controls, restore.value)) {
        std::cerr << "The worker's binary64 operation did not exhibit the requested control\n";
        return 1;
    }
    const auto thread = cp::verify_checkpoint_thread_controls(*saved, plan, {});
    if (!thread) {
        if (thread.error().code == core::FailureCode::CheckpointIncompatible) {
            std::cout << "Live worker controls CheckpointIncompatible\n";
            return 6;
        }
        return failed("live worker control verification", thread.error());
    }
    std::cout << "Thread floating-point controls match\n";
    // The changed-caller positive control exercises its own record. The revalidated dense
    // execution uses the original numerical environment and its separately captured workers.
    _mm_setcsr(restore.value);
    const auto workers = solve_dense_worker_ranges(residual_workers, plan);
    if (!workers)
        return failed("fresh dense residual solve", workers.error());
    const auto compared =
        cp::verify_checkpoint_dense_residual_execution(*saved, *workers, plan, {});
    if (!compared) {
        if (compared.error().code == core::FailureCode::CheckpointIncompatible) {
            std::cout << "Solved residual workers CheckpointIncompatible\n";
            return 6;
        }
        return failed("fresh dense residual worker verification", compared.error());
    }
    std::cout << "Solved residual workers match\n";
    return 0;
}
} // namespace

UVLAS_RUNTIME_PROCESS_ENTRY(int argc, char** argv) try {
    // Make the probe build visibly different in its immutable image bytes.
    std::cout << UVLAS_RUNTIME_PROCESS_MARKER << '\n';
    if (build_info().uncommitted_changes || build_info().commit == "unknown")
        std::cout << "Source identity unavailable\n";
    if (argc == 3 && std::string_view{argv[1]} == "save")
        return on_worker([&] { return save(argv[2]); });
    if (argc == 4 && std::string_view{argv[1]} == "verify")
        return on_worker([&] { return verify(argv[2], argv[3], ThreadControls::Default); });
    if (argc == 5 && std::string_view{argv[1]} == "verify") {
        const std::string_view mode{argv[4]};
        if (mode == "environment-main")
            return verify(argv[2], argv[3], ThreadControls::Default, 3, true);
        if (mode == "environment-round-up")
            return verify(argv[2], argv[3], ThreadControls::RoundUp, 3, true);
        if (mode == "environment-two")
            return verify(argv[2], argv[3], ThreadControls::Default, 2, true);
        if (mode == "build")
            return on_worker(
                [&] { return verify(argv[2], argv[3], ThreadControls::Default, 3, true); });
        if (mode == "two-residual-workers")
            return on_worker([&] { return verify(argv[2], argv[3], ThreadControls::Default, 2); });
        if (mode == "round-up")
            return on_worker([&] { return verify(argv[2], argv[3], ThreadControls::RoundUp); });
        if (mode == "flush-outputs")
            return on_worker(
                [&] { return verify(argv[2], argv[3], ThreadControls::FlushOutputs); });
        if (mode == "zero-inputs")
            return on_worker([&] { return verify(argv[2], argv[3], ThreadControls::ZeroInputs); });
    }
    std::cerr << "Unexpected runtime test probe arguments\n";
    return 1;
} catch (const std::exception& error) {
    std::cerr << "Runtime test probe failed: " << error.what() << '\n';
    return 1;
}
#else
UVLAS_RUNTIME_PROCESS_ENTRY(int, char**) {
    return 77;
}
#endif
