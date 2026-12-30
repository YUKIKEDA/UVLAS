#include "io/external_detail.hpp"
#include "io/input_quotas.hpp"
#include "io/reference_native.hpp"
#include "numeric/owned_array.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <limits>

namespace uvlas::io::reference_detail {
namespace {
template <class T, class F>
numeric::Result<T> guarded(std::optional<ReferenceIssue>& issue, std::stop_token stop,
                           F&& execute) noexcept try {
    issue.emplace();
    active(stop);
    auto result = execute(*issue);
    active(stop);
    issue.reset();
    return result;
} catch (Stop e) {
    issue->reason = e.why;
    return std::unexpected(numeric::Failure{e.code, "PrepareModel"});
} catch (const std::bad_alloc&) {
    issue->reason = Why::Limit;
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "PrepareModel"});
} catch (const std::length_error&) {
    issue->reason = Why::Limit;
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "PrepareModel"});
} catch (...) {
    issue->reason = Why::Open;
    return std::unexpected(numeric::Failure{Code::InvalidInput, "PrepareModel"});
}
template <class T>
void room(numeric::Array<T>& dst, Size n, DocumentBudget& budget) {
    admit(n <= dst.max_size());
    charge(budget, n, sizeof(T));
    dst.reserve(n);
}
Handle pin(const std::filesystem::path& root) {
    require(!root.empty() && root.native().find(std::filesystem::path::value_type{}) ==
                                 std::filesystem::path::string_type::npos,
            Why::Origin);
    return open_root(root);
}
} // namespace
std::string normalize(Text original, SnapshotLimits& limits, DocumentBudget& budget) {
    debit(limits.work, original.size());
    require(!original.empty() && original.find_first_of("/\\") != 0 &&
                original.find_last_of("/\\") != original.size() - 1 &&
                original.find(':') == Text::npos && original.find(char{}) == Text::npos,
            Why::Path);
    charge(budget, original.size() + 1);
    std::string path;
    path.reserve(original.size());
    U depth = 0;
    while (!original.empty()) {
        const auto item = original.substr(0, original.find_first_of("/\\"));
        original.remove_prefix(item.size() + (item.size() < original.size() ? 1U : 0U));
        if (item.empty() || item == ".")
            continue;
        if (item == "..") {
            require(depth != 0, Why::RootEscape);
            --depth;
            path.resize(depth ? path.rfind('/') : 0);
        } else {
            admit(depth < limits.depth);
            if (depth++)
                path.push_back('/');
            path.append(item);
        }
    }
    require(depth != 0, Why::Path);
    debit(limits.path_bytes, path.size());
    return path;
}
Info pin_manifest(const std::filesystem::path& manifest, Origin& origin, DocumentBudget& memory,
                  std::stop_token stop) {
    require(manifest.has_filename(), Why::Path);
    auto name = manifest.filename().u8string();
    Text text{reinterpret_cast<const char*>(name.data()), name.size()};
    require(text != "." && text != ".." && text.find_first_of("/\\:") == Text::npos &&
                text.find(char{}) == Text::npos,
            Why::Path);
    auto parent = manifest.parent_path();
    origin.root = pin(parent.empty() ? std::filesystem::path{"."} : parent);
    active(stop);
    origin.manifest = open_descendant(origin.root, std::string(text), memory, stop);
    auto info = describe(origin.manifest);
    origin.identity = info.identity;
    return info;
}
void snapshot(const Handle& file, Info before, FileLimits one, FileLimits& pool,
              DocumentBudget& memory, std::stop_token stop, numeric::Array<std::byte>& data,
              const SourceDigest* declared) {
    active(stop);
    admit(before.length <= one.bytes && before.length <= data.max_size());
    debit(pool.bytes, before.length);
    admit(one.requested > before.length && pool.requested > before.length);
    admit(one.hashed >= before.length);
    debit(pool.hashed, before.length);
    charge(memory, before.length);
    data.resize(static_cast<Size>(before.length));
    verify_reads(
        data, before, one, pool, stop, [&](auto output) { return pull(file, output); },
        [&] { return describe(file); });
    if (declared) {
        boost::hash2::sha2_256 hash;
        std::span<const std::byte> content{data};
        constexpr Size block = 64 * 1024;
        while (!content.empty()) {
            active(stop);
            const auto n = std::min(block, content.size());
            hash.update(content.data(), n);
            content = content.subspan(n);
        }
        auto digest = hash.result();
        require(std::equal(digest.begin(), digest.end(), declared->begin()), Why::Digest);
    }
}
namespace {
FieldCatalog parse(std::span<const std::byte> raw, SourceId id, AcquisitionLimits limits,
                   DocumentBudget& memory, std::stop_token stop) {
    active(stop);
    std::optional<InputDiagnostic> syntax;
    auto doc = read_document(raw, id, Envelope::Case, limits.input, memory, syntax);
    if (!doc)
        throw Stop{doc.error().code == Code::ResourceExceeded ? Why::Limit : Why::Format,
                   doc.error().code};
    try {
        (void)schema_detail::apply_quotas(*doc, limits.input);
    } catch (Code code) {
        throw Stop{code == Code::ResourceExceeded ? Why::Limit : Why::Format, code};
    }
    std::optional<CatalogIssue> schema;
    auto catalog = catalog_fields(*doc, limits.catalog, memory, stop, schema);
    active(stop);
    if (!catalog)
        throw Stop{catalog.error().code == Code::ResourceExceeded ? Why::Limit : Why::Format,
                   catalog.error().code};
    return std::move(*catalog);
}
} // namespace
class Collector {
public:
    static RootSnapshots run(const ReferenceInput& input, SnapshotLimits limits,
                             DocumentBudget& memory, std::stop_token stop, ReferenceIssue& issue) {
        auto identity = input.catalog_.identity();
        require(input.origin_ && identity.has_value(), Why::Origin);
        const auto& origin = *input.origin_;
        auto files = input.catalog_.files();
        admit(files.size() <= limits.declarations);
        require(files.empty() || origin.root.valid(), Why::Origin);
        RootSnapshots result(*identity);
        room(result.edges_, files.size(), memory);
        room(result.files_, std::min<U>(files.size(), limits.sources), memory);
        // The catalog already checked that repeated source IDs have identical
        // paths, roles and digests. Check all paths before opening any file.
        for (const auto& ref : files) {
            active(stop);
            issue.node = ref.node;
            debit(limits.work, 1);
            Size index = 0;
            for (auto& prior : result.files_) {
                debit(limits.work, 1);
                if (prior.id.value == ref.id.value)
                    break;
                ++index;
            }
            if (index == result.files_.size()) {
                admit(index < limits.sources);
                auto path = normalize(ref.path, limits, memory);
                charge(memory, ref.path.size() + 1);
                result.files_.push_back(
                    {ref.id, std::string(ref.path), std::move(path), ref.role, ref.digest, {}});
            }
            result.edges_.push_back({ref.node, index});
        }
        numeric::Array<NativeId> identities;
        room(identities, result.files_.size(), memory);
        for (auto& edge : result.edges_) {
            if (edge.source < identities.size())
                continue;
            active(stop);
            issue.node = edge.node;
            issue.size.reset();
            auto& src = result.files_[edge.source];
            auto handle = open_descendant(origin.root, src.path, memory, stop);
            active(stop);
            const auto info = describe(handle);
            issue.size = info.length;
            if (origin.identity) {
                debit(limits.work, 1);
                require(info.identity != *origin.identity, Why::Cycle);
            }
            for (auto& previous : identities) {
                debit(limits.work, 1);
                require(info.identity != previous, Why::Duplicate);
            }
            identities.push_back(info.identity);
            snapshot(handle, info, limits.file, limits.total, memory, stop, src.bytes, &src.digest);
        }
        return result;
    }
};
} // namespace uvlas::io::reference_detail
namespace uvlas::io {
using namespace reference_detail;
ReferenceInput::ReferenceInput(ReferenceInput&&) noexcept = default;
ReferenceInput& ReferenceInput::operator=(ReferenceInput&&) noexcept = default;
ReferenceInput::~ReferenceInput() = default;
ReferenceInput::ReferenceInput(FieldCatalog catalog, std::unique_ptr<Origin> origin) noexcept
    : catalog_(std::move(catalog)), origin_(std::move(origin)) {}
numeric::Result<ReferenceInput>
ReferenceInput::file(const std::filesystem::path& manifest, SourceId id, AcquisitionLimits limits,
                     DocumentBudget& memory, std::stop_token stop,
                     std::optional<ReferenceIssue>& diagnostic) noexcept {
    return guarded<ReferenceInput>(diagnostic, stop, [&](ReferenceIssue& issue) {
        charge(memory, sizeof(Origin));
        auto origin = std::make_unique<Origin>();
        auto info = pin_manifest(manifest, *origin, memory, stop);
        issue.size = info.length;
        admit(info.length <= limits.input.source);
        numeric::Array<std::byte> raw;
        auto pool = limits.manifest;
        snapshot(origin->manifest, info, limits.manifest, pool, memory, stop, raw, nullptr);
        return ReferenceInput(parse(raw, id, limits, memory, stop), std::move(origin));
    });
}
numeric::Result<ReferenceInput>
ReferenceInput::memory(std::span<const std::byte> raw, SourceId id,
                       const std::optional<std::filesystem::path>& root, AcquisitionLimits limits,
                       DocumentBudget& memory, std::stop_token stop,
                       std::optional<ReferenceIssue>& diagnostic) noexcept {
    return guarded<ReferenceInput>(diagnostic, stop, [&](ReferenceIssue&) {
        charge(memory, sizeof(Origin));
        auto origin = std::make_unique<Origin>();
        auto catalog = parse(raw, id, limits, memory, stop);
        if (root)
            origin->root = pin(*root);
        require(origin->root.valid() || catalog.files().empty(), Why::Origin);
        return ReferenceInput(std::move(catalog), std::move(origin));
    });
}
numeric::Result<MatchedRequirements> ReferenceInput::match_requirements(
    const std::filesystem::path& path, SourceId id, SiFileLimits limits, DocumentBudget& memory,
    std::optional<SiMapIssue>& issue, const std::stop_token& stop) const noexcept try {
    using namespace reference_detail;
    issue.reset();
    active(stop);
    const auto identity = catalog_.identity();
    require(origin_ && identity && id.value != identity->source.value, Why::Origin);
    admit(path.native().size() <= limits.path_bytes / sizeof(std::filesystem::path::value_type));
    const auto input = schema_detail::apply_quotas(
        schema_detail::ExternalAccess::document(catalog_), limits.input);
    Origin request;
    const auto before = pin_manifest(path, request, memory, stop);
    require(!origin_->identity || *origin_->identity != before.identity, Why::Duplicate);
    admit(before.length <= input.source);
    numeric::Array<std::byte> bytes;
    snapshot(request.manifest, before, limits.file, limits.file, memory, stop, bytes, nullptr);
    std::optional<InputDiagnostic> diagnostic;
    auto doc = read_document(bytes, id, Envelope::SiRequirements, input, memory, diagnostic);
    if (!doc)
        return std::unexpected(doc.error());
    auto rows = catalog_.match(*doc, limits.match, memory, stop, issue);
    if (!rows)
        return std::unexpected(rows.error());
    active(stop);
    return MatchedRequirements{std::move(*doc), std::move(*rows)};
} catch (const reference_detail::Stop& f) {
    return std::unexpected(numeric::Failure(f.code, "si.file"));
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "si.file"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "si.file"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "si.file"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "si.file"));
}
numeric::Result<void> ReferenceInput::check_origin(CaseUse use) const noexcept {
    if (origin_ && (use == CaseUse::Prepare || (use == CaseUse::Run && origin_->root.valid()) ||
                    (use == CaseUse::Resume && origin_->manifest.valid())))
        return {};
    return std::unexpected(numeric::Failure{Code::InvalidInput, "PrepareModel"});
}
numeric::Result<RootSnapshots>
acquire_root_references(const ReferenceInput& parent, SnapshotLimits limits, DocumentBudget& memory,
                        std::stop_token stop, std::optional<ReferenceIssue>& diagnostic) noexcept {
    return guarded<RootSnapshots>(diagnostic, stop, [&](ReferenceIssue& issue) {
        return Collector::run(parent, limits, memory, stop, issue);
    });
}
numeric::Result<std::span<const std::byte>>
RootSnapshots::lookup(const FieldCatalog& parent, SourceId source,
                      std::string_view role) const& noexcept {
    auto id = parent.identity();
    if (!id || id->source.value != identity_.source.value || id->bytes != identity_.bytes ||
        id->digest != identity_.digest)
        return std::unexpected(numeric::Failure{Code::StaleGeneration, "PrepareModel"});
    for (auto& f : files_)
        if (f.id.value == source.value && f.role == role)
            return std::span<const std::byte>{f.bytes};
    return std::unexpected(numeric::Failure{Code::InvalidInput, "PrepareModel"});
}

LoadedCase::LoadedCase(ReferenceInput&& input, std::optional<RootSnapshots>&& files) noexcept
    : input_(std::move(input)), files_(std::move(files)) {}

numeric::Result<LoadedCase> LoadedCase::capture(ReferenceInput&& parent, SnapshotLimits limits,
                                                DocumentBudget& memory, std::stop_token stop,
                                                std::optional<ReferenceIssue>& issue) noexcept {
    issue.reset();
    if (stop.stop_requested()) {
        issue.emplace().reason = Why::Stop;
        return std::unexpected(numeric::Failure{Code::Cancelled, "PrepareModel"});
    }
    if (auto valid = parent.check_origin(CaseUse::Prepare); !valid) {
        issue.emplace().reason = Why::Origin;
        return std::unexpected(valid.error());
    }
    if (parent.catalog().files().empty())
        return LoadedCase(std::move(parent), std::nullopt);
    auto files = acquire_root_references(parent, limits, memory, stop, issue);
    if (!files)
        return std::unexpected(files.error());
    return LoadedCase(std::move(parent), std::move(*files));
}
} // namespace uvlas::io
