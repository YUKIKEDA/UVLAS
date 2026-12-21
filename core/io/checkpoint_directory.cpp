#include "io/checkpoint_directory.hpp"

#include "io/checkpoint_native.hpp"
#include "io/external_detail.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <atomic>
#include <charconv>
#include <chrono>
#include <limits>

namespace uvlas::io::reference_detail {
class RestartAccess {
public:
    static const Handle& root(const ReferenceInput& input) {
        if (!input.origin_ || !input.origin_->root.valid())
            throw Code::InvalidInput;
        return input.origin_->root;
    }
};
} // namespace uvlas::io::reference_detail
namespace uvlas::io::checkpoint_detail {
namespace {
namespace native = checkpoint_native;
namespace ref = reference_detail;
using numeric::Code;
using ref::Handle;
using U = std::uint64_t;
using Bytes = std::span<const std::byte>;
using Text = std::string_view;
using File = std::vector<unsigned char>;
constexpr auto corrupt = Code::CheckpointCorrupt, limit = Code::ResourceExceeded;
constexpr Text prefix = "checkpoint-";
void require(bool ok, Code code = corrupt) {
    if (!ok)
        throw code;
}
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error().code;
    return std::move(*x);
}
template <class F>
auto guarded(F f) noexcept -> numeric::Result<decltype(f())> {
    auto fail = [](Code code) {
        return std::unexpected(numeric::Failure(code, "checkpoint.directory"));
    };
    try {
        return f();
    } catch (Code code) {
        return fail(code);
    } catch (const ref::Stop& e) {
        return fail(e.code == Code::InvalidInput ? corrupt : e.code);
    } catch (const std::bad_alloc&) {
        return fail(limit);
    } catch (const std::length_error&) {
        return fail(limit);
    } catch (...) {
        return fail(corrupt);
    }
}
std::string final_name(U number) {
    return std::string(prefix) + std::to_string(number);
}
std::optional<U> parse(Text name) {
    if (!name.starts_with(prefix))
        return {};
    name.remove_prefix(prefix.size());
    if (name.empty() || (name.size() > 1 && name[0] == '0'))
        return {};
    U n{};
    const auto end = name.data() + name.size();
    const auto result = std::from_chars(name.data(), end, n);
    if (result.ec != std::errc{} || result.ptr != end)
        return {};
    return n;
}
std::string filename(const std::string& name) {
    return "chunk-" + name + ".bin";
}
struct Context {
    DirectoryLimits cap;
    const std::stop_token& stop;
    void poll() const {
        ref::active(stop);
    }
    void transfer(U n) {
        poll();
        ref::debit(cap.transferred, n);
    }
    SourceDigest digest(Bytes bytes) const {
        boost::hash2::sha2_256 hash;
        while (!bytes.empty()) {
            poll();
            const auto part = bytes.first(std::min<std::size_t>(65536, bytes.size()));
            hash.update(part.data(), part.size());
            bytes = bytes.subspan(part.size());
        }
        SourceDigest result{};
        std::ranges::copy(hash.result(), result.begin());
        return result;
    }
    File read(const Handle& root, const std::string& name, std::optional<U> exact,
              DocumentBudget& memory) {
        poll();
        auto file = ref::open_descendant(root, name, memory, stop);
        const auto before = ref::describe(file);
        if (exact)
            require(*exact == before.length);
        else
            require(before.length <= cap.manifest.json.source, limit);
        transfer(before.length);
        File bytes;
        require(before.length <= bytes.max_size(), limit);
        ref::charge(memory, before.length);
        bytes.resize(before.length);
        auto left = std::as_writable_bytes(std::span(bytes));
        while (!left.empty()) {
            poll();
            auto n = ref::pull(file, left.first(std::min<std::size_t>(65536, left.size())));
            require(n != 0);
            left = left.subspan(n);
        }
        std::byte extra{};
        require(!ref::pull(file, {&extra, 1}) && ref::describe(file) == before);
        poll();
        return bytes;
    }
    void check_names(const Handle& root, const std::vector<ChunkSpec>& specs) {
        auto remaining = cap.entries;
        std::vector<unsigned char> seen(specs.size(), 0);
        bool manifest = false;
        native::enumerate(root, remaining, stop, [&](Text name) {
            if (name == "manifest.json") {
                require(!manifest);
                manifest = true;
                return;
            }
            require(name.starts_with("chunk-") && name.ends_with(".bin") && name.size() > 10);
            name.remove_prefix(6);
            name.remove_suffix(4);
            auto i = std::ranges::lower_bound(specs, name, {}, &ChunkSpec::name);
            require(i != specs.end() && i->name == name);
            auto& present = seen[static_cast<std::size_t>(i - specs.begin())];
            require(!present);
            present = 1;
        });
        require(manifest && std::ranges::all_of(seen, [](auto b) { return b != 0; }));
    }
    LoadedDirectory load(const Handle& parent, U number, const Fingerprints& ids,
                         const SourceDigest* expected) {
        poll();
        auto root = native::directory(parent, final_name(number), false);
        return opened(root, number, ids, expected, {cap.storage});
    }
    LoadedDirectory opened(const Handle& root, U number, const Fingerprints& ids,
                           const SourceDigest* expected, DocumentBudget memory) {
        auto raw = read(root, "manifest.json", {}, memory);
        const auto bytes = std::as_bytes(std::span(raw));
        auto hash = digest(bytes);
        if (expected)
            require(hash == *expected);
        auto specs = take(decode_manifest(ids, bytes, cap.manifest, stop));
        ref::charge(memory, specs.size(), sizeof(CheckpointChunk) + 1);
        check_names(root, specs);
        LoadedDirectory result{{number, hash}, {}};
        result.chunks.reserve(specs.size());
        for (const auto& spec : specs) {
            ref::charge(memory, spec.name.size() + 1);
            ref::charge(memory, spec.shape.size(), sizeof(std::int64_t));
            auto data = read(root, filename(spec.name), spec.bytes, memory);
            result.chunks.push_back(
                {spec.name, spec.dtype, spec.shape, std::move(data), spec.sha256});
        }
        auto ok = verify_chunks(specs, result.chunks, cap.manifest, stop);
        if (!ok)
            throw ok.error().code;
        poll();
        return result;
    }
};
} // namespace
numeric::Result<NodeView> CaseDirectory::budget_for(const ReferenceInput& input) const noexcept {
    const auto identity = input.catalog().identity();
    if (!identity || source.source.value != identity->source.value ||
        source.digest != identity->digest)
        return std::unexpected(numeric::Failure(Code::StaleGeneration, "Recover"));
    const auto root = schema_detail::ExternalAccess::document(input.catalog()).root();
    if (root)
        if (auto restart = root->find("restart"))
            if (auto budget = restart->find("budget"))
                return *budget;
    return std::unexpected(numeric::Failure(Code::InvalidInput, "Recover"));
}
numeric::Result<CaseDirectory> acquire_case(const ReferenceInput& input, const Fingerprints& ids,
                                            RestartLimits limits,
                                            std::optional<RestartIssue>& issue,
                                            const std::stop_token& stop) noexcept {
    issue.emplace();
    auto selected = guarded([&] {
        Context ctx{limits.directory, stop};
        ctx.poll();
        const auto restart =
            schema_detail::field(schema_detail::ExternalAccess::root(input.catalog()), "restart");
        const auto node = schema_detail::field(restart, "directory");
        issue->node = node.ordinal();
        const auto& parent = ref::RestartAccess::root(input);
        const auto original = schema_detail::text(node);
        ref::admit(original.size() <= limits.original_bytes);
        DocumentBudget memory{limits.directory.storage};
        SnapshotLimits paths{};
        paths.work = limits.original_bytes;
        paths.path_bytes = limits.normalized_bytes;
        paths.depth = limits.components;
        std::string path;
        try {
            path = ref::normalize(original, paths, memory);
        } catch (const ref::Stop& failure) {
            throw failure.code;
        }
        const auto slash = path.rfind('/');
        const auto number = parse(Text(path).substr(slash == Text::npos ? 0 : slash + 1));
        require(number.has_value(), Code::InvalidInput);
        const auto digest_node = schema_detail::field(restart, "manifest_sha256");
        const auto digest = schema_detail::parse_digest(schema_detail::text(digest_node));
        const auto mode = schema_detail::tag(restart, "compatibility");
        const auto identity = input.catalog().identity();
        require(identity.has_value(), Code::StaleGeneration);
        require(mode == "same_environment_bitwise" || mode == "qualified_cross_environment",
                Code::InvalidInput);
        const auto compatibility = mode == "same_environment_bitwise"
                                       ? Compatibility::SameEnvironmentBitwise
                                       : Compatibility::QualifiedCrossEnvironment;
        ctx.poll();
        auto root = ref::open_descendant(parent, path, memory, stop, true);
        return CaseDirectory{ctx.opened(root, *number, ids, &digest, memory), compatibility,
                             *identity};
    });
    if (!selected)
        return std::unexpected(numeric::Failure(selected.error().code, "Recover"));
    issue.reset();
    return selected;
}
numeric::Result<SavedDirectory> commit(const std::filesystem::path& path, U number,
                                       const Fingerprints& ids,
                                       std::span<const CheckpointChunk> chunks,
                                       DirectoryLimits limits,
                                       const std::stop_token& stop) noexcept {
    return guarded([&] {
        Context ctx{limits, stop};
        ctx.poll();
        require(chunks.size() < limits.entries, limit);
        const auto manifest = take(encode_manifest(ids, chunks, limits.manifest, stop));
        const auto bytes = std::as_bytes(std::span(manifest));
        const auto specs = take(decode_manifest(ids, bytes, limits.manifest, stop));
        const SavedDirectory result{number, ctx.digest(bytes)};
        const auto destination = final_name(number);
        static std::atomic<U> count{};
        const auto temporary =
            ".uvlas-stage-" +
            std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()) + "-" +
            std::to_string(count.fetch_add(1));
        DocumentBudget persistent{limits.storage};
        ref::charge(persistent, chunks.size() + 1, sizeof(std::string) + 80);
        std::vector<std::string> files;
        files.reserve(chunks.size() + 1);
        for (const auto& c : chunks)
            files.push_back(filename(c.name));
        files.emplace_back("manifest.json");
        const auto parent = ref::open_root(path);
        auto stage = native::directory(parent, temporary, true);
        std::size_t started = 0;
        try {
            auto write = [&](Bytes data, const SourceDigest& hash) {
                ctx.transfer(data.size());
                const auto& name = files[started++];
                native::write_file(stage, name, data, stop);
                auto scratch = persistent;
                auto copy = ctx.read(stage, name, data.size(), scratch);
                require(ctx.digest(std::as_bytes(std::span(copy))) == hash);
            };
            for (const auto& c : chunks)
                write(std::as_bytes(std::span(c.bytes)), c.sha256);
            write(bytes, result.manifest);
            ctx.check_names(stage, specs);
            ctx.poll();
            native::publish(parent, stage, temporary, destination);
        } catch (...) {
            native::discard(parent, stage, temporary, std::span(files).first(started));
            throw;
        }
        return result;
    });
}
numeric::Result<LoadedDirectory> acquire(const std::filesystem::path& path, SavedDirectory saved,
                                         const Fingerprints& ids, DirectoryLimits limits,
                                         const std::stop_token& stop) noexcept {
    return guarded([&] {
        Context ctx{limits, stop};
        ctx.poll();
        return ctx.load(ref::open_root(path), saved.number, ids, &saved.manifest);
    });
}
numeric::Result<LoadedDirectory> acquire_selected(const std::filesystem::path& path,
                                                  const Fingerprints& ids, DirectoryLimits limits,
                                                  const std::stop_token& stop) noexcept {
    return guarded([&] {
        Context ctx{limits, stop};
        ctx.poll();
        using Path = std::filesystem::path;
        require(!path.empty() && path.native().find(Path::value_type{}) == Path::string_type::npos,
                Code::InvalidInput);
        require(path.native().size() <= limits.storage / sizeof(Path::value_type), limit);
        const auto selected = path.has_filename() ? path : path.parent_path();
        const auto leaf = selected.filename();
        require(leaf.native().size() <= prefix.size() + 20, Code::InvalidInput);
        std::string name;
        for (auto c : leaf.native()) {
            require(static_cast<unsigned int>(c) < 128U, Code::InvalidInput);
            name.push_back(static_cast<char>(c));
        }
        auto number = parse(name);
        require(number.has_value(), Code::InvalidInput);
        const auto parent = selected.parent_path();
        return ctx.load(ref::open_root(parent.empty() ? Path(".") : parent), *number, ids, nullptr);
    });
}
numeric::Result<LoadedDirectory> latest(const std::filesystem::path& path, const Fingerprints& ids,
                                        DirectoryLimits limits,
                                        const std::stop_token& stop) noexcept {
    return guarded([&]() -> LoadedDirectory {
        Context ctx{limits, stop};
        ctx.poll();
        auto parent = ref::open_root(path);
        std::vector<U> numbers;
        auto entries = limits.entries;
        native::enumerate(parent, entries, stop, [&](Text name) {
            if (auto n = parse(name)) {
                require(numbers.size() < limits.candidates, limit);
                ref::debit(ctx.cap.storage, 2 * sizeof(U));
                numbers.push_back(*n);
            }
        });
        std::ranges::sort(numbers, [&](U a, U b) {
            ctx.poll();
            return a > b;
        });
        for (auto n : numbers) {
            auto result = guarded([&] { return ctx.load(parent, n, ids, nullptr); });
            if (result)
                return std::move(*result);
            const auto code = result.error().code;
            if (code != corrupt && code != Code::CheckpointIncompatible)
                throw code;
        }
        ctx.poll();
        throw corrupt;
    });
}
} // namespace uvlas::io::checkpoint_detail
