#include "io/reference_native.hpp"

#include "numeric/owned_array.hpp"

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <cstring>
#include <windows.h>
#include <winternl.h>
#elif defined(__linux__)
#include <cerrno>
#include <fcntl.h>
#include <linux/openat2.h>
#include <sys/stat.h>
#include <sys/syscall.h>
#include <unistd.h>
#else
#error "Case reference acquisition requires Linux or Windows"
#endif

namespace uvlas::io::reference_detail {
#ifdef _WIN32
Handle::~Handle() {
    if (valid())
        static_cast<void>(CloseHandle(data_));
}
namespace {
constexpr DWORD share = FILE_SHARE_READ | FILE_SHARE_WRITE;
constexpr DWORD directory =
    FILE_LIST_DIRECTORY | FILE_TRAVERSE | FILE_READ_ATTRIBUTES | SYNCHRONIZE;
void inspect(HANDLE h, bool folder) {
    FILE_ATTRIBUTE_TAG_INFO attr{};
    require(GetFileType(h) == FILE_TYPE_DISK &&
                GetFileInformationByHandleEx(h, FileAttributeTagInfo, &attr, sizeof(attr)),
            Why::Open);
    require((attr.FileAttributes & FILE_ATTRIBUTE_REPARSE_POINT) == 0, Why::Link);
    require(((attr.FileAttributes & FILE_ATTRIBUTE_DIRECTORY) != 0) == folder, Why::NotRegular);
}
} // namespace
Handle open_root(const std::filesystem::path& path) {
    HANDLE raw = CreateFileW(path.c_str(), directory, share, nullptr, OPEN_EXISTING,
                             FILE_FLAG_BACKUP_SEMANTICS | FILE_FLAG_OPEN_REPARSE_POINT, nullptr);
    require(raw != INVALID_HANDLE_VALUE, Why::Open);
    Handle held{raw};
    inspect(raw, true);
    DWORD caps = 0;
    if (!GetVolumeInformationByHandleW(raw, nullptr, 0, nullptr, nullptr, &caps, nullptr, 0) ||
        !(caps & FILE_SUPPORTS_OPEN_BY_FILE_ID))
        throw Stop{Why::Unsupported, Code::Unsupported};
    return held;
}
Handle open_descendant(const Handle& root, const std::string& path, DocumentBudget& memory,
                       std::stop_token stop, bool as_directory) {
    // Keep all ancestors pinned without delete sharing through the final lookup.
    Size count = 0, largest = 0, current = 0;
    for (char c : path)
        if (c == '/') {
            ++count;
            current = 0;
        } else
            largest = std::max(largest, ++current);
    admit(largest <= INT_MAX);
    charge(memory, count, sizeof(Handle));
    charge(memory, largest, sizeof(wchar_t));
    numeric::Array<Handle> parents(count);
    numeric::Array<wchar_t> scratch(largest);
    HANDLE parent = root.get();
    Size start = 0;
    for (Size i = 0; i <= count; ++i) {
        active(stop);
        auto segment = Text{path}.substr(start);
        segment = segment.substr(0, segment.find('/'));
        const auto units = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, segment.data(),
                                               static_cast<int>(segment.size()), scratch.data(),
                                               static_cast<int>(largest));
        require(units > 0 && static_cast<unsigned>(units) <= USHRT_MAX / sizeof(wchar_t),
                Why::Path);
        auto width = static_cast<USHORT>(static_cast<unsigned>(units) * sizeof(wchar_t));
        UNICODE_STRING name{width, width, scratch.data()};
        OBJECT_ATTRIBUTES object{sizeof(OBJECT_ATTRIBUTES),
                                 parent,
                                 &name,
                                 OBJ_CASE_INSENSITIVE | OBJ_DONT_REPARSE,
                                 nullptr,
                                 nullptr};
        HANDLE raw = nullptr;
        IO_STATUS_BLOCK status{};
        const bool folder = i < count || as_directory;
        const auto result = NtCreateFile(
            &raw, folder ? directory : (FILE_READ_DATA | FILE_READ_ATTRIBUTES | SYNCHRONIZE),
            &object, &status, nullptr, 0, share, FILE_OPEN,
            FILE_OPEN_REPARSE_POINT | FILE_SYNCHRONOUS_IO_NONALERT |
                (folder ? FILE_DIRECTORY_FILE : FILE_NON_DIRECTORY_FILE),
            nullptr, 0);
        if (result < 0) {
            const auto error = RtlNtStatusToDosError(result);
            if (error == ERROR_NOT_ENOUGH_MEMORY || error == ERROR_TOO_MANY_OPEN_FILES ||
                error == ERROR_OUTOFMEMORY)
                throw Stop{Why::Limit, Code::ResourceExceeded};
            throw Stop{error == ERROR_REPARSE_POINT_ENCOUNTERED ? Why::Link : Why::Open};
        }
        Handle held{raw};
        inspect(raw, folder);
        if (i == count)
            return held;
        parents[i] = std::move(held);
        parent = raw;
        start += segment.size() + 1;
    }
    throw Stop{Why::Open};
}
Info describe(const Handle& file) {
    FILE_ID_INFO id{};
    FILE_BASIC_INFO basic{};
    FILE_STANDARD_INFO meta{};
    auto h = file.get();
    inspect(h, false);
    if (!GetFileInformationByHandleEx(h, FileIdInfo, &id, sizeof(id)))
        throw Stop{Why::Unsupported, Code::Unsupported};
    require(GetFileInformationByHandleEx(h, FileBasicInfo, &basic, sizeof(basic)) &&
                GetFileInformationByHandleEx(h, FileStandardInfo, &meta, sizeof(meta)) &&
                meta.EndOfFile.QuadPart >= 0,
            Why::Read);
    NativeId key{id.VolumeSerialNumber, {}};
    static_assert(sizeof(key.id) == sizeof(id.FileId.Identifier));
    std::memcpy(key.id.data(), id.FileId.Identifier, sizeof(key.id));
    if (!key.id[0] && !key.id[1])
        throw Stop{Why::Unsupported, Code::Unsupported};
    return {key,
            static_cast<U>(meta.EndOfFile.QuadPart),
            {static_cast<U>(basic.LastWriteTime.QuadPart),
             static_cast<U>(basic.ChangeTime.QuadPart), 0, 0}};
}
Size pull(const Handle& file, std::span<std::byte> bytes) {
    DWORD done = 0;
    require(ReadFile(file.get(), bytes.data(), static_cast<DWORD>(bytes.size()), &done, nullptr) !=
                FALSE,
            Why::Read);
    return done;
}
#else
Handle::~Handle() {
    if (valid())
        static_cast<void>(::close(data_));
}
Handle open_root(const std::filesystem::path& path) {
    Handle held{::open(path.c_str(), O_CLOEXEC | O_DIRECTORY | O_NOFOLLOW | O_RDONLY)};
    require(held.valid(), Why::Open);
    return held;
}
Handle open_descendant(const Handle& root, const std::string& path, DocumentBudget&,
                       std::stop_token stop, bool as_directory) {
    active(stop);
    return open_beneath(root, path, as_directory,
                        [](int fd, const char* relative, const open_how& policy) {
                            return ::syscall(SYS_openat2, fd, relative, &policy, sizeof(policy));
                        });
}
Info describe(const Handle& file) {
    struct stat meta{};
    require(::fstat(file.get(), &meta) == 0, Why::Read);
    require(S_ISREG(meta.st_mode) && meta.st_size >= 0, Why::NotRegular);
    if (!meta.st_ino)
        throw Stop{Why::Unsupported, Code::Unsupported};
    return {{meta.st_dev, {meta.st_ino, 0}},
            static_cast<U>(meta.st_size),
            {static_cast<U>(meta.st_mtim.tv_sec), static_cast<U>(meta.st_mtim.tv_nsec),
             static_cast<U>(meta.st_ctim.tv_sec), static_cast<U>(meta.st_ctim.tv_nsec)}};
}
Size pull(const Handle& file, std::span<std::byte> bytes) {
    const auto n = ::read(file.get(), bytes.data(), bytes.size());
    require(n >= 0, Why::Read);
    return static_cast<Size>(n);
}
#endif
} // namespace uvlas::io::reference_detail
