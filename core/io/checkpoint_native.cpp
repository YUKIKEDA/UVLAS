#include "io/checkpoint_native.hpp"

#include <array>
#include <locale>
#include <memory>
#include <new>
#include <ostream>
#include <streambuf>
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <cstring>
#include <windows.h>
#include <winternl.h>
#else
#include <cerrno>
#include <dirent.h>
#include <fcntl.h>
#include <sys/stat.h>
#include <sys/syscall.h>
#include <unistd.h>
#endif
namespace uvlas::io::checkpoint_native {
namespace {
using numeric::Code;
void check(bool ok, Code code = Code::CheckpointCorrupt) {
    if (!ok)
        throw code;
}
bool component(Text name) noexcept {
    return !name.empty() && name != "." && name != ".." && name.size() <= 80 &&
           std::ranges::all_of(name, [](char c) {
               return (c >= 'a' && c <= 'z') || (c >= '0' && c <= '9') || c == '-' || c == '_' ||
                      c == '.';
           });
}
void entry(Text name, U& remaining, const std::stop_token& stop,
           const std::function<void(Text)>& visit) {
    reference_detail::active(stop);
    if (name == "." || name == "..")
        return;
    reference_detail::debit(remaining, 1);
    visit(name);
}
#ifdef _WIN32
constexpr ACCESS_MASK folder_access =
    FILE_LIST_DIRECTORY | FILE_TRAVERSE | FILE_READ_ATTRIBUTES | SYNCHRONIZE;
Handle child(const Handle& root, const std::string& part, ACCESS_MASK access, bool create,
             bool folder) {
    std::wstring wide(part.begin(), part.end());
    check(!wide.empty() && wide.size() <= USHRT_MAX / sizeof(wchar_t));
    const auto size = static_cast<USHORT>(wide.size() * sizeof(wchar_t));
    UNICODE_STRING name{size, size, wide.data()};
    OBJECT_ATTRIBUTES object{sizeof(OBJECT_ATTRIBUTES), root.get(), &name,
                             OBJ_DONT_REPARSE,          nullptr,    nullptr};
    HANDLE raw = nullptr;
    IO_STATUS_BLOCK result{};
    const auto status =
        NtCreateFile(&raw, access | SYNCHRONIZE | FILE_READ_ATTRIBUTES, &object, &result, nullptr,
                     0, FILE_SHARE_READ | FILE_SHARE_WRITE, create ? FILE_CREATE : FILE_OPEN,
                     FILE_OPEN_REPARSE_POINT | FILE_SYNCHRONOUS_IO_NONALERT |
                         (folder ? FILE_DIRECTORY_FILE : FILE_NON_DIRECTORY_FILE),
                     nullptr, 0);
    if (status < 0) {
        const auto error = RtlNtStatusToDosError(status);
        if (error == ERROR_NOT_ENOUGH_MEMORY || error == ERROR_TOO_MANY_OPEN_FILES ||
            error == ERROR_DISK_FULL)
            throw Code::ResourceExceeded;
        throw create ? Code::InvalidInput : Code::CheckpointCorrupt;
    }
    Handle held{raw};
    FILE_ATTRIBUTE_TAG_INFO info{};
    check(GetFileInformationByHandleEx(raw, FileAttributeTagInfo, &info, sizeof(info)) != FALSE);
    check(!(info.FileAttributes & FILE_ATTRIBUTE_REPARSE_POINT));
    return held;
}
void mark_delete(const Handle& file) noexcept {
    FILE_DISPOSITION_INFO info{TRUE};
    (void)SetFileInformationByHandle(file.get(), FileDispositionInfo, &info, sizeof(info));
}
#else
void success(bool ok, Code fallback = Code::CheckpointCorrupt) {
    if (ok)
        return;
    switch (errno) {
    case ENOMEM:
    case ENFILE:
    case EMFILE:
    case ENOSPC:
    case EDQUOT:
        throw Code::ResourceExceeded;
    case ENOSYS:
    case EOPNOTSUPP:
        throw Code::Unsupported;
    default:
        throw fallback;
    }
}
bool same_directory(const Handle& parent, const Handle& stage, const std::string& name) noexcept {
    struct stat a{}, b{};
    return ::fstat(stage.get(), &a) == 0 &&
           ::fstatat(parent.get(), name.c_str(), &b, AT_SYMLINK_NOFOLLOW) == 0 &&
           a.st_dev == b.st_dev && a.st_ino == b.st_ino;
}
#endif
} // namespace
Handle directory(const Handle& parent, const std::string& name, bool create) {
    check(component(name), Code::InvalidInput);
#ifdef _WIN32
    return child(parent, name, folder_access | (create ? (DELETE | FILE_ADD_FILE) : 0), create,
                 true);
#else
    if (create)
        success(::mkdirat(parent.get(), name.c_str(), 0700) == 0, Code::InvalidInput);
    DocumentBudget memory{};
    return reference_detail::open_descendant(parent, name, memory, {}, true);
#endif
}
namespace {
void send_bytes(const Handle& file, std::span<const std::byte> bytes, const std::stop_token& stop) {
    while (!bytes.empty()) {
        reference_detail::active(stop);
        const auto size = std::min<std::size_t>(bytes.size(), 65536);
#ifdef _WIN32
        DWORD done = 0;
        check(WriteFile(file.get(), bytes.data(), static_cast<DWORD>(size), &done, nullptr) !=
                      FALSE &&
                  done > 0,
              Code::ResourceExceeded);
#else
        const auto done = ::write(file.get(), bytes.data(), size);
        if (done < 0 && errno == EINTR)
            continue;
        check(done > 0, Code::ResourceExceeded);
#endif
        bytes = bytes.subspan(static_cast<std::size_t>(done));
    }
}

class TextBuffer final : public std::streambuf {
    const Handle& file_;
    const std::stop_token& stop_;
    std::array<char, 4096> bytes_;
    int sync() override {
        const auto size = static_cast<std::size_t>(pptr() - pbase());
        send_bytes(file_, std::as_bytes(std::span(bytes_.data(), size)), stop_);
        setp(bytes_.data(), bytes_.data() + bytes_.size());
        return 0;
    }
    int_type overflow(int_type ch) override {
        sync();
        if (!traits_type::eq_int_type(ch, traits_type::eof())) {
            *pptr() = traits_type::to_char_type(ch);
            pbump(1);
        }
        return traits_type::not_eof(ch);
    }

public:
    TextBuffer(const Handle& file, const std::stop_token& stop) : file_(file), stop_(stop) {
        setp(bytes_.data(), bytes_.data() + bytes_.size());
    }
};
template <class Emit>
void create_file(const Handle& root, const std::string& name, const Emit& emit) {
    check(component(name), Code::InvalidInput);
#ifdef _WIN32
    auto file = child(root, name, FILE_WRITE_DATA, true, false);
#else
    Handle file{::openat(root.get(), name.c_str(),
                         O_WRONLY | O_CREAT | O_EXCL | O_CLOEXEC | O_NOFOLLOW, 0600)};
    success(file.valid(), Code::InvalidInput);
#endif
    emit(file);
#ifdef _WIN32
    check(FlushFileBuffers(file.get()) != FALSE, Code::ResourceExceeded);
    check(CloseHandle(file.release()) != FALSE, Code::ResourceExceeded);
#else
    check(::fsync(file.get()) == 0, Code::ResourceExceeded);
    check(::close(file.release()) == 0, Code::ResourceExceeded);
#endif
}
} // namespace
void write_file(const Handle& root, const std::string& name, std::span<const std::byte> bytes,
                const std::stop_token& stop) {
    create_file(root, name, [&](const Handle& file) { send_bytes(file, bytes, stop); });
}
void write_text(const Handle& root, const std::string& name, const std::stop_token& stop,
                const std::function<void(std::ostream&)>& emit) {
    create_file(root, name, [&](const Handle& file) {
        TextBuffer buffer(file, stop);
        std::ostream out(&buffer);
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.imbue(std::locale::classic());
        emit(out);
        out.flush();
    });
}
void publish(const Handle& parent, const Handle& stage, const std::string& temporary,
             const std::string& destination) {
    check(component(temporary) && component(destination), Code::InvalidInput);
#ifdef _WIN32
    (void)temporary;
    const std::wstring name(destination.begin(), destination.end());
    alignas(FILE_RENAME_INFO) std::array<unsigned char, sizeof(FILE_RENAME_INFO) + 128> data{};
    auto* info = ::new (data.data()) FILE_RENAME_INFO{};
    info->ReplaceIfExists = FALSE;
    info->RootDirectory = parent.get();
    const auto length = name.size() * sizeof(wchar_t);
    check(length <= 128);
    info->FileNameLength = static_cast<DWORD>(length);
    std::memcpy(info->FileName, name.data(), length);
    IO_STATUS_BLOCK ios{};
    // Native FileRenameInformation permits a pinned RootDirectory.
    using Rename = NTSTATUS(NTAPI*)(HANDLE, PIO_STATUS_BLOCK, PVOID, ULONG, FILE_INFORMATION_CLASS);
    const auto symbol = GetProcAddress(GetModuleHandleW(L"ntdll.dll"), "NtSetInformationFile");
    check(symbol != nullptr, Code::Unsupported);
    Rename rename_file{};
    static_assert(sizeof(rename_file) == sizeof(symbol));
    std::memcpy(&rename_file, &symbol, sizeof(symbol));
    check(rename_file(stage.get(), &ios, info,
                      static_cast<ULONG>(offsetof(FILE_RENAME_INFO, FileName) + length),
                      static_cast<FILE_INFORMATION_CLASS>(10)) >= 0,
          Code::InvalidInput);
#else
    check(::fsync(stage.get()) == 0, Code::ResourceExceeded);
    check(same_directory(parent, stage, temporary));
    const auto result = ::syscall(SYS_renameat2, parent.get(), temporary.c_str(), parent.get(),
                                  destination.c_str(), RENAME_NOREPLACE);
    if (result < 0 && errno == EINVAL)
        throw Code::Unsupported;
    success(result == 0, Code::InvalidInput);
#endif
}
void discard(const Handle& parent, const Handle& stage, const std::string& temporary,
             std::span<const std::string> created) noexcept {
    if (!component(temporary) || !temporary.starts_with(".uvlas-stage-") ||
        !std::ranges::all_of(created, component))
        return;
#ifdef _WIN32
    (void)parent;
    (void)temporary;
    for (const auto& name : created) {
        try {
            mark_delete(child(stage, name, DELETE, false, false));
        } catch (...) {
        }
    }
    mark_delete(stage);
#else
    for (const auto& name : created)
        (void)::unlinkat(stage.get(), name.c_str(), 0);
    if (same_directory(parent, stage, temporary))
        (void)::unlinkat(parent.get(), temporary.c_str(), AT_REMOVEDIR);
#endif
}
void enumerate(const Handle& root, U& remaining, const std::stop_token& stop,
               const std::function<void(Text)>& visit) {
#ifdef _WIN32
    alignas(FILE_ID_BOTH_DIR_INFO) std::array<unsigned char, 16384> data{};
    auto mode = FileIdBothDirectoryRestartInfo;
    for (;;) {
        reference_detail::active(stop);
        if (!GetFileInformationByHandleEx(root.get(), mode, data.data(),
                                          static_cast<DWORD>(data.size()))) {
            check(GetLastError() == ERROR_NO_MORE_FILES);
            return;
        }
        mode = FileIdBothDirectoryInfo;
        std::size_t offset = 0;
        for (;;) {
            check(offset <= data.size() - sizeof(FILE_ID_BOTH_DIR_INFO));
            const auto* item = reinterpret_cast<const FILE_ID_BOTH_DIR_INFO*>(data.data() + offset);
            check(item->FileNameLength <=
                  data.size() - offset - offsetof(FILE_ID_BOTH_DIR_INFO, FileName));
            std::string name;
            for (std::size_t i = 0; i < item->FileNameLength / sizeof(wchar_t); ++i) {
                auto c = item->FileName[i];
                name.push_back(c <= 127 ? static_cast<char>(c) : '?');
            }
            entry(name, remaining, stop, visit);
            if (!item->NextEntryOffset)
                break;
            offset += item->NextEntryOffset;
        }
    }
#else
    Handle copy{::openat(root.get(), ".", O_DIRECTORY | O_RDONLY | O_CLOEXEC)};
    success(copy.valid());
    auto* raw = ::fdopendir(copy.get());
    success(raw != nullptr);
    (void)copy.release();
    auto close_dir = [](DIR* d) { (void)::closedir(d); };
    std::unique_ptr<DIR, decltype(close_dir)> stream(raw, close_dir);
    for (;;) {
        reference_detail::active(stop);
        errno = 0;
        const auto* item = ::readdir(stream.get());
        if (!item) {
            success(!errno);
            return;
        }
        entry(item->d_name, remaining, stop, visit);
    }
#endif
}
} // namespace uvlas::io::checkpoint_native
