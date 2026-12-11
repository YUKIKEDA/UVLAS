#include "checkpoint_windows_images.hpp"

#if defined(_WIN32) && defined(_MSC_VER) && defined(_M_X64)
#include "checkpoint_pe_image.hpp"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <limits>
#include <locale>
#include <windows.h>

// PSAPI requires the Windows base types to be defined first.
#include <psapi.h>
#include <vcruntime_exception.h>

// Keep relocation metadata in the UVLAS-owned image that links this observer.
// DLLs already built by another producer still require a readable mapped table.
#pragma comment(linker, "/SECTION:.reloc,!D")

namespace uvlas::io::detail {
namespace {

struct HeldModule {
    HMODULE value{};

    HeldModule() = default;
    HeldModule(const HeldModule&) = delete;
    HeldModule& operator=(const HeldModule&) = delete;
    ~HeldModule() {
        if (value)
            static_cast<void>(FreeLibrary(value));
    }
};

[[nodiscard]] bool mapped_range(const void* base, std::uintptr_t start, std::size_t size,
                                bool executable) noexcept {
    while (size != 0) {
        MEMORY_BASIC_INFORMATION region{};
        // Windows supplies the bounds of each mapped range as native addresses.
        // NOLINTNEXTLINE(performance-no-int-to-ptr)
        if (VirtualQuery(reinterpret_cast<LPCVOID>(start), &region, sizeof(region)) !=
                sizeof(region) ||
            region.AllocationBase != base || region.Type != MEM_IMAGE || region.State != MEM_COMMIT)
            return false;
        const auto read_only =
            executable ? region.Protect == PAGE_EXECUTE_READ
                       : region.Protect == PAGE_READONLY || region.Protect == PAGE_EXECUTE_READ;
        const auto first = reinterpret_cast<std::uintptr_t>(region.BaseAddress);
        if (!read_only || start < first || start - first >= region.RegionSize)
            return false;
        const auto count = (std::min)(size, region.RegionSize - (start - first));
        start += count;
        size -= count;
    }
    return true;
}

bool read_held_image(const void* base, std::uint32_t rva, std::span<std::byte> buffer) noexcept {
    const auto start = reinterpret_cast<std::uintptr_t>(base) + rva;
    if (!mapped_range(base, start, buffer.size(), false))
        return false;
    SIZE_T count{};
    // Copy mapped bytes through the OS, so unexpected unmapping never faults in the parser.
    // NOLINTNEXTLINE(performance-no-int-to-ptr)
    return ReadProcessMemory(GetCurrentProcess(), reinterpret_cast<LPCVOID>(start), buffer.data(),
                             buffer.size(), &count) != FALSE &&
           count == buffer.size() && mapped_range(base, start, buffer.size(), false);
}

[[nodiscard]] std::optional<CheckpointPeImage> hold_image(HeldModule& held, const void* provider,
                                                          const void* expected_base) noexcept {
    // FROM_ADDRESS increments the reference count on the selected module. A changed
    // mapping between the address query and this operation is rejected.
    if (!GetModuleHandleExW(GET_MODULE_HANDLE_EX_FLAG_FROM_ADDRESS, static_cast<LPCWSTR>(provider),
                            &held.value) ||
        held.value != expected_base)
        return {};
    MODULEINFO module{};
    if (!K32GetModuleInformation(GetCurrentProcess(), held.value, &module,
                                 static_cast<DWORD>(sizeof(module))))
        return {};
    const auto base = reinterpret_cast<std::uintptr_t>(module.lpBaseOfDll);
    if (module.lpBaseOfDll != expected_base || module.SizeOfImage == 0 ||
        module.SizeOfImage > (std::numeric_limits<std::uintptr_t>::max)() - base)
        return {};
    return CheckpointPeImage{base, module.SizeOfImage, module.lpBaseOfDll, read_held_image};
}

} // namespace

core::Result<CheckpointWindowsImageRoles>
observe_checkpoint_windows_images(const void* uvlas_code, CheckpointRuntimeImageLimits limits,
                                  core::Operation operation, const std::stop_token& stop) noexcept {
    using Code = core::FailureCode;
    const auto fail = [operation](Code code) {
        return std::unexpected(core::Failure{code, operation});
    };
    const auto fma = static_cast<double (*)(double, double, double)>(&std::fma);
    const std::array providers{
        uvlas_code,
        reinterpret_cast<const void*>(&_errno),
        reinterpret_cast<const void*>(fma),
        reinterpret_cast<const void*>(&std::locale::classic),
        reinterpret_cast<const void*>(&__std_exception_copy),
    };
    std::array<HeldModule, providers.size()> modules{};
    std::array<CheckpointPeImage, providers.size()> images{};
    std::array<std::size_t, providers.size()> owner{};
    CheckpointWindowsImageRoles roles{};
    for (std::size_t slot = 0; slot < providers.size(); ++slot) {
        if (stop.stop_requested())
            return fail(Code::Cancelled);
        MEMORY_BASIC_INFORMATION mapping{};
        if (VirtualQuery(providers[slot], &mapping, sizeof(mapping)) != sizeof(mapping) ||
            mapping.AllocationBase == nullptr || mapping.Type != MEM_IMAGE)
            return fail(Code::Unsupported);
        const auto base = reinterpret_cast<std::uintptr_t>(mapping.AllocationBase);
        auto prior = std::size_t{0};
        while (prior < slot && images[prior].base != base)
            ++prior;
        if (prior == slot) {
            if (limits.maximum_loaded_objects == 0)
                return fail(Code::ResourceExceeded);
            --limits.maximum_loaded_objects;
            const auto held = hold_image(modules[slot], providers[slot], mapping.AllocationBase);
            if (!held)
                return fail(Code::Unsupported);
            images[slot] = *held;
        } else {
            images[slot] = images[prior];
        }
        owner[slot] = prior;
        const auto address = reinterpret_cast<std::uintptr_t>(providers[slot]);
        if (address < base || address - base >= images[slot].size ||
            !mapped_range(mapping.AllocationBase, address, 1, true))
            return fail(Code::Unsupported);
        roles[slot].provider_rva = address - base;
    }

    for (std::size_t slot = 0; slot < roles.size(); ++slot) {
        if (stop.stop_requested())
            return fail(Code::Cancelled);
        if (owner[slot] < slot) {
            roles[slot].digest = roles[owner[slot]].digest;
            continue;
        }
        const auto digest = digest_checkpoint_pe_image(
            images[slot], static_cast<std::uint32_t>(roles[slot].provider_rva),
            limits.maximum_hashed_bytes, operation, stop);
        if (!digest)
            return std::unexpected(digest.error());
        roles[slot].digest = *digest;
    }
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    return roles;
}

} // namespace uvlas::io::detail
#endif
