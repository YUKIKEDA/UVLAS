#include "checkpoint_runtime_images.hpp"

#include "checkpoint_environment_record.hpp"

#include <algorithm>
#include <array>

#if defined(_WIN32) && defined(_MSC_VER) && defined(_M_X64)
#include "checkpoint_windows_images.hpp"
#endif
#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
#include "source_digest.hpp"

#include <bit>
#include <cmath>
#include <dlfcn.h>
#include <gnu/libc-version.h>
#include <limits>
#include <link.h>
#include <locale>
#if defined(__SANITIZE_ADDRESS__)
#include <sys/uio.h>
#include <unistd.h>
#endif
#include <unwind.h>
#endif

namespace uvlas::io::detail {
namespace {
using core::Failure;
using core::FailureCode;
using core::Operation;
using core::Result;

#if defined(_WIN32) && defined(_MSC_VER) && defined(_M_X64)
constexpr std::uint64_t version = 2;
#else
constexpr std::uint64_t version = 1;
#endif
constexpr std::size_t image_count = 5;
constexpr core::Index field_count = 1 + 5 * image_count;
static_assert(field_count == checkpoint_runtime_images_words);
constexpr std::array shape{field_count};
using Fields = std::array<std::uint64_t, field_count>;

struct LoadedRole {
    SourceDigest digest;
    std::uint64_t symbol_offset;
};

[[maybe_unused]] void encode_role(Fields& fields, std::size_t& field,
                                  const LoadedRole& loaded) noexcept {
    const auto& bytes = loaded.digest.bytes;
    for (std::size_t first = 0; first < bytes.size(); first += 8) {
        std::uint64_t word = 0;
        for (std::size_t index = 0; index < 8; ++index)
            word |= std::to_integer<std::uint64_t>(bytes[first + index]) << (8 * index);
        fields[field++] = word;
    }
    fields[field++] = loaded.symbol_offset;
}

[[nodiscard]] std::unexpected<Failure> fail(FailureCode code, Operation operation) noexcept {
    return std::unexpected(Failure{code, operation});
}

#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
using ProgramHeader = ElfW(Phdr);
using Dynamic = ElfW(Dyn);
using Symbol = ElfW(Sym);

[[nodiscard]] std::span<const ProgramHeader> headers(const dl_phdr_info& image) noexcept {
    return {image.dlpi_phdr, image.dlpi_phnum};
}

[[nodiscard]] std::optional<std::uintptr_t> mapped_start(const dl_phdr_info& image,
                                                         const ProgramHeader& segment) noexcept {
    constexpr auto address_max = std::numeric_limits<std::uintptr_t>::max();
    if (segment.p_vaddr > address_max - image.dlpi_addr) {
        return {};
    }
    const std::uintptr_t first = image.dlpi_addr + segment.p_vaddr;
    if (segment.p_memsz > address_max - first || segment.p_filesz > segment.p_memsz) {
        return {};
    }
    return first;
}

[[nodiscard]] const std::byte* loaded_bytes(std::uintptr_t address) noexcept {
    // The loader represents mapped ELF addresses as integers in the program headers.
    // NOLINTNEXTLINE(performance-no-int-to-ptr)
    return reinterpret_cast<const std::byte*>(address);
}

[[nodiscard]] bool contains_file_range(const dl_phdr_info& image, const ProgramHeader& segment,
                                       std::uintptr_t first, std::uint64_t length) noexcept {
    const auto begin = mapped_start(image, segment);
    return begin && first >= *begin && first - *begin <= segment.p_filesz &&
           length <= segment.p_filesz - (first - *begin);
}

[[nodiscard]] bool relocation_safe(const dl_phdr_info& image) noexcept {
    for (const auto& segment : headers(image)) {
        if (segment.p_type != PT_DYNAMIC) {
            continue;
        }
        const auto begin = mapped_start(image, segment);
        if (!begin || *begin % alignof(Dynamic) != 0 || segment.p_filesz % sizeof(Dynamic) != 0 ||
            !std::ranges::any_of(headers(image), [&](const ProgramHeader& load) {
                return load.p_type == PT_LOAD && (load.p_flags & PF_R) != 0 &&
                       contains_file_range(image, load, *begin, segment.p_filesz);
            })) {
            return false;
        }
        const std::span entries{reinterpret_cast<const Dynamic*>(loaded_bytes(*begin)),
                                segment.p_filesz / sizeof(Dynamic)};
        for (const auto& entry : entries) {
            if (entry.d_tag == DT_NULL) {
                return true;
            }
            if (entry.d_tag == DT_TEXTREL ||
                (entry.d_tag == DT_FLAGS && (entry.d_un.d_val & DF_TEXTREL) != 0)) {
                return false;
            }
        }
        return false;
    }
    // A fully static ELF image may have no dynamic segment.
    return true;
}

[[nodiscard]] bool resolved_provider(const dl_phdr_info& image, std::uintptr_t address) noexcept {
    Dl_info info{};
    void* entry = nullptr; // NOLINT(misc-const-correctness) dladdr1 requires void**.
    if (dladdr1(loaded_bytes(address), &info, &entry, RTLD_DL_SYMENT) == 0) {
        return std::ranges::none_of(headers(image), [](const ProgramHeader& header) {
            return header.p_type == PT_DYNAMIC;
        });
    }
    // A canonical PLT entry can carry an undefined dynamic symbol with a nonzero value.
    const auto* symbol = static_cast<const Symbol*>(entry);
    return symbol == nullptr || symbol->st_shndx != SHN_UNDEF;
}

void hash_word(boost::hash2::sha2_256& hash, std::uint64_t value) noexcept {
    std::array<std::byte, 8> bytes{};
    for (auto& byte : bytes) {
        byte = static_cast<std::byte>(value & 255U);
        value >>= 8U;
    }
    hash.update(bytes.data(), bytes.size());
}

struct Capture {
    std::array<std::uintptr_t, image_count> addresses;
    std::array<std::optional<LoadedRole>, image_count> roles{};
    CheckpointRuntimeImageLimits remaining;
    Operation operation;
    const std::stop_token& stop;
    std::optional<Failure> failure{};

    Capture(std::array<std::uintptr_t, image_count> providers, CheckpointRuntimeImageLimits limits,
            Operation capture_operation, const std::stop_token& cancellation) noexcept
        : addresses(providers),
          remaining(limits),
          operation(capture_operation),
          stop(cancellation) {}

    [[nodiscard]] Result<SourceDigest> hash_image(const dl_phdr_info& image) noexcept {
        if (!relocation_safe(image)) {
            return fail(FailureCode::Unsupported, operation);
        }
        constexpr std::string_view domain = "uvlas.checkpoint.runtime-elf-image/1";
        boost::hash2::sha2_256 hash;
        hash.update(domain.data(), domain.size());
        for (const auto& segment : headers(image)) {
            if (segment.p_type != PT_LOAD || (segment.p_flags & (PF_R | PF_W)) != PF_R) {
                continue;
            }
            const auto begin = mapped_start(image, segment);
            if (!begin) {
                return fail(FailureCode::Unsupported, operation);
            }
            if (segment.p_filesz > remaining.maximum_hashed_bytes) {
                return fail(FailureCode::ResourceExceeded, operation);
            }
            remaining.maximum_hashed_bytes -= segment.p_filesz;
            hash_word(hash, segment.p_vaddr);
            hash_word(hash, segment.p_flags);
            hash_word(hash, segment.p_filesz);
            std::span bytes{loaded_bytes(*begin), segment.p_filesz};
            while (!bytes.empty()) {
                if (stop.stop_requested()) {
                    return fail(FailureCode::Cancelled, operation);
                }
#if defined(__SANITIZE_ADDRESS__)
                // The ELF mapping includes ASan redzones between globals. Read its
                // exact bytes through the kernel without unpoisoning those objects.
                std::array<std::byte, 4096> buffer;
                const auto batch = bytes.first(std::min(bytes.size(), buffer.size()));
                const iovec local{buffer.data(), batch.size()};
                const auto address = *begin + (segment.p_filesz - bytes.size());
                const iovec remote{std::bit_cast<void*>(address), batch.size()};
                const auto copied = process_vm_readv(getpid(), &local, 1, &remote, 1, 0);
                if (copied != static_cast<ssize_t>(batch.size())) {
                    return fail(FailureCode::Unsupported, operation);
                }
                hash.update(buffer.data(), batch.size());
#else
                const auto batch = bytes.first(std::min(bytes.size(), std::size_t{64} * 1024));
                hash.update(batch.data(), batch.size());
#endif
                bytes = bytes.subspan(batch.size());
            }
        }
        return finish_source_digest(hash);
    }

    [[nodiscard]] Result<void> inspect(const dl_phdr_info& image) noexcept {
        if (stop.stop_requested()) {
            return fail(FailureCode::Cancelled, operation);
        }
        if (remaining.maximum_loaded_objects == 0) {
            return fail(FailureCode::ResourceExceeded, operation);
        }
        --remaining.maximum_loaded_objects;

        std::optional<SourceDigest> digest;
        for (std::size_t index = 0; index < addresses.size(); ++index) {
            if (roles[index] ||
                !std::ranges::any_of(headers(image), [&](const ProgramHeader& segment) {
                    return segment.p_type == PT_LOAD &&
                           (segment.p_flags & (PF_R | PF_W | PF_X)) == (PF_R | PF_X) &&
                           contains_file_range(image, segment, addresses[index], 1);
                })) {
                continue;
            }
            if (!resolved_provider(image, addresses[index])) {
                return fail(FailureCode::Unsupported, operation);
            }
            if (!digest) {
                const auto hashed = hash_image(image);
                if (!hashed) {
                    return std::unexpected(hashed.error());
                }
                digest = *hashed;
            }
            roles[index] = LoadedRole{*digest, addresses[index] - image.dlpi_addr};
        }
        return {};
    }

    static int visit(dl_phdr_info* image, std::size_t, void* argument) noexcept {
        auto& capture = *static_cast<Capture*>(argument);
        const auto result = capture.inspect(*image);
        if (!result) {
            capture.failure = result.error();
            return 1;
        }
        return std::ranges::all_of(capture.roles,
                                   [](const auto& digest) { return digest.has_value(); })
                   ? 1
                   : 0;
    }
};
#endif

[[nodiscard]] Result<Fields> observe_runtime_images(CheckpointRuntimeImageLimits limits,
                                                    Operation operation,
                                                    const std::stop_token& stop) noexcept {
    if (stop.stop_requested()) {
        return fail(FailureCode::Cancelled, operation);
    }
#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
    const auto fma = static_cast<double (*)(double, double, double)>(&std::fma);
    Capture capture{{reinterpret_cast<std::uintptr_t>(&observe_runtime_images),
                     reinterpret_cast<std::uintptr_t>(&gnu_get_libc_version),
                     reinterpret_cast<std::uintptr_t>(fma),
                     reinterpret_cast<std::uintptr_t>(&std::locale::classic),
                     reinterpret_cast<std::uintptr_t>(&_Unwind_Resume)},
                    limits,
                    operation,
                    stop};
    const int completed = dl_iterate_phdr(Capture::visit, &capture);
    if (capture.failure) {
        return std::unexpected(*capture.failure);
    }
    if (stop.stop_requested()) {
        return fail(FailureCode::Cancelled, operation);
    }
    if (completed != 1) {
        return fail(FailureCode::Unsupported, operation);
    }
    Fields result{version};
    std::size_t field = 1;
    for (const auto& role : capture.roles) {
        if (!role) {
            return fail(FailureCode::Unsupported, operation);
        }
        encode_role(result, field, *role);
    }
    return result;
#elif defined(_WIN32) && defined(_MSC_VER) && defined(_M_X64)
    const auto capture = observe_checkpoint_windows_images(
        reinterpret_cast<const void*>(&observe_runtime_images), limits, operation, stop);
    if (!capture)
        return std::unexpected(capture.error());
    Fields result{version};
    std::size_t field = 1;
    for (const auto& role : *capture)
        encode_role(result, field, {role.digest, role.provider_rva});
    return result;
#else
    (void)limits;
    return fail(FailureCode::Unsupported, operation);
#endif
}
} // namespace

Result<CheckpointChunk> encode_checkpoint_runtime_images(CheckpointRuntimeImageLimits limits,
                                                         CheckpointChunkLimits chunk_limits,
                                                         core::ResourcePlan& plan,
                                                         const std::stop_token& stop) noexcept {
    const auto fields = observe_runtime_images(limits, Operation::SaveCheckpoint, stop);
    if (!fields) {
        return std::unexpected(fields.error());
    }
    return CheckpointChunk::encode(shape, std::span<const std::uint64_t>{*fields}, chunk_limits,
                                   plan, stop);
}

Result<void> verify_checkpoint_runtime_images(const LoadedCheckpointDirectory& checkpoint,
                                              CheckpointRuntimeImageLimits limits,
                                              core::ResourcePlan& plan,
                                              const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto recorded = read_checkpoint_environment_record(
        checkpoint, checkpoint_runtime_images_name, field_count, plan, stop);
    if (!recorded) {
        return std::unexpected(recorded.error());
    }
    if (recorded->values().front() != version) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    const auto live = observe_runtime_images(limits, operation, stop);
    if (!live) {
        return std::unexpected(live.error());
    }
    if (!std::ranges::equal(recorded->values(), *live)) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    return {};
}

} // namespace uvlas::io::detail
