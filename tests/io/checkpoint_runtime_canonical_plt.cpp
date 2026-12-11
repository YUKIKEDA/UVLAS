#include "checkpoint_runtime_images.hpp"

#include <iostream>

#if defined(__linux__) && defined(__GLIBC__) && defined(__x86_64__)
#include <dlfcn.h>
#include <gnu/libc-version.h>

int main() {
    using namespace uvlas;
    static constexpr char executable_marker[] = "checkpoint runtime canonical PLT";
    Dl_info symbol{};
    Dl_info executable{};
    // Taking this address in the non-PIE caller gives the executable a canonical PLT entry.
    const auto* anchor = reinterpret_cast<const void*>(&gnu_get_libc_version);
    if (dladdr(anchor, &symbol) == 0 || dladdr(executable_marker, &executable) == 0 ||
        symbol.dli_fbase != executable.dli_fbase) {
        std::cerr << "The non-PIE caller did not supply a canonical libc PLT entry\n";
        return 1;
    }

    core::ResourcePlan plan{12'000'000};
    const auto record = io::detail::encode_checkpoint_runtime_images({256, 128ULL * 1024 * 1024},
                                                                     {4, 1024}, plan, {});
    if (record || record.error().code != core::FailureCode::Unsupported) {
        std::cerr << "Runtime provenance did not refuse the unresolved libc provider\n";
        return 1;
    }
    std::cout << "Unresolved libc provider refused\n";
    return 0;
}
#else
int main() {
    return 77;
}
#endif
