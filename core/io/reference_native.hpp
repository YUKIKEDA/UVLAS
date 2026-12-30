#pragma once
#include "io/references.hpp"
#include "numeric/owned_array.hpp"

#include <utility>
#ifdef __linux__
#include <cerrno>
#include <fcntl.h>
#include <linux/openat2.h>
#endif

namespace uvlas::io::reference_detail {
using Size = std::size_t;
using U = std::uint64_t;
using Text = std::string_view;
using Why = ReferenceReason;
using numeric::Code;
struct Stop {
    Why why;
    Code code = Code::InvalidInput;
};
inline void require(bool ok, Why why) {
    if (!ok)
        throw Stop{why};
}
inline void admit(bool ok) {
    if (!ok)
        throw Stop{Why::Limit, Code::ResourceExceeded};
}
inline void active(std::stop_token stop) {
    if (stop.stop_requested())
        throw Stop{Why::Stop, Code::Cancelled};
}
inline void debit(U& available, U amount) {
    admit(amount <= available);
    available -= amount;
}
inline void charge(DocumentBudget& memory, U n, U width = 1) {
    admit(memory.charged <= memory.capacity && n <= (memory.capacity - memory.charged) / width);
    memory.charged += n * width;
}
struct NativeId {
    U volume;
    std::array<U, 2> id;
    bool operator==(const NativeId&) const = default;
};
struct Info {
    NativeId identity;
    U length;
    std::array<U, 4> changes;
    bool operator==(const Info&) const = default;
};
// The reader advances a single pinned cursor. An extra byte is always requested,
// including for empty files, and charged to both individual and aggregate plans.
template <class Reader, class Inspect>
void verify_reads(std::span<std::byte> data, Info before, FileLimits& one, FileLimits& pool,
                  std::stop_token stop, Reader reader, Inspect after) {
    auto read = [&](std::span<std::byte> bytes) {
        active(stop);
        debit(one.reads, 1);
        debit(pool.reads, 1);
        debit(one.requested, bytes.size());
        debit(pool.requested, bytes.size());
        auto length = reader(bytes);
        active(stop);
        require(length <= bytes.size(), Why::Read);
        return length;
    };
    std::span remaining{data};
    constexpr Size block = 64 * 1024;
    while (!remaining.empty()) {
        auto n = read(remaining.first(std::min(block, remaining.size())));
        require(n > 0, Why::Modified);
        remaining = remaining.subspan(n);
    }
    std::byte extra{};
    require(!read({&extra, 1}) && before == after(), Why::Modified);
    active(stop);
}
class Handle {
public:
#ifdef _WIN32
    using Raw = void*;
    static constexpr Raw invalid = nullptr;
#else
    using Raw = int;
    static constexpr Raw invalid = -1;
#endif
    explicit Handle(Raw value = invalid) : data_(value) {}
    Handle(Handle&& old) noexcept : data_(std::exchange(old.data_, invalid)) {}
    Handle& operator=(Handle&& other) noexcept {
        std::swap(data_, other.data_);
        return *this;
    }
    ~Handle();
    [[nodiscard]] Raw release() noexcept {
        return std::exchange(data_, invalid);
    }
    [[nodiscard]] Raw get() const {
        return data_;
    }
    [[nodiscard]] bool valid() const {
        return data_ != invalid;
    }

private:
    Raw data_;
};
#ifdef __linux__
// Keep capability and resource failures distinct. Never retry under a
// weaker resolution policy if the kernel cannot open this descendant.
template <class Open>
Handle open_beneath(const Handle& root, const std::string& path, bool as_directory, Open open) {
    open_how policy{};
    policy.flags = O_RDONLY | O_CLOEXEC | O_NONBLOCK | O_NOCTTY;
    if (as_directory)
        policy.flags |= O_DIRECTORY;
    policy.resolve = RESOLVE_BENEATH | RESOLVE_NO_SYMLINKS;
    long fd = open(root.get(), path.c_str(), policy);
    if (fd < 0) {
        if (errno == ENOSYS || errno == EINVAL || errno == EOPNOTSUPP)
            throw Stop{Why::Unsupported, Code::Unsupported};
        if (errno == ENOMEM || errno == EMFILE || errno == ENFILE)
            throw Stop{Why::Limit, Code::ResourceExceeded};
        throw Stop{errno == ELOOP ? Why::Link : Why::Open};
    }
    return Handle{static_cast<int>(fd)};
}
#endif
struct Origin {
    Handle root, manifest;
    std::optional<NativeId> identity;
};
class RestartAccess {
public:
    static const Handle& root(const ReferenceInput& input) {
        if (!input.origin_ || !input.origin_->root.valid())
            throw Code::InvalidInput;
        return input.origin_->root;
    }
};
Info pin_manifest(const std::filesystem::path&, Origin&, DocumentBudget&, std::stop_token);
void snapshot(const Handle&, Info, FileLimits, FileLimits&, DocumentBudget&, std::stop_token,
              numeric::Array<std::byte>&, const SourceDigest*);
Handle open_root(const std::filesystem::path&);
std::string normalize(Text, SnapshotLimits&, DocumentBudget&);
Handle open_descendant(const Handle&, const std::string&, DocumentBudget&, std::stop_token,
                       bool as_directory = false);
Info describe(const Handle&);
Size pull(const Handle&, std::span<std::byte>);
} // namespace uvlas::io::reference_detail
