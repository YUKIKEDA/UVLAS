#include "io/checkpoint_manifest.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <charconv>
#include <limits>
#include <stdexcept>
namespace uvlas::io {
namespace {
using U = std::uint64_t;
using Text = std::string_view;
using numeric::Code;
constexpr auto corrupt = Code::CheckpointCorrupt, incompatible = Code::CheckpointIncompatible,
               limit = Code::ResourceExceeded;
constexpr std::array<Text, 7> fields{"model",     "basis",     "material", "constraint",
                                     "algorithm", "precision", "version"};
constexpr std::array<Text, 3> types{"f64", "i64", "u64"};
constexpr Text digits = "0123456789abcdef";
void check(bool ok, Code c = corrupt) {
    if (!ok)
        throw c;
}
template <class F>
auto attempt_manifest(F f) noexcept -> numeric::Result<decltype(f())> {
    try {
        if constexpr (std::is_void_v<decltype(f())>) {
            f();
            return {};
        } else
            return f();
    } catch (Code c) {
        return std::unexpected(numeric::Failure(c, "checkpoint.manifest"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(limit, "checkpoint.manifest"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(limit, "checkpoint.manifest"));
    } catch (...) {
        return std::unexpected(numeric::Failure(corrupt, "checkpoint.manifest"));
    }
}
struct Work {
    ManifestLimits limits;
    const std::stop_token& stop;
    void poll() const {
        check(!stop.stop_requested(), Code::Cancelled);
    }
    void reserve(U n, U bytes = 1) {
        poll();
        check(n <= limits.storage / bytes, limit);
        limits.storage -= n * bytes;
    }
    void count(U n) {
        poll();
        check(n > 0);
        check(n <= limits.chunks, limit);
    }
    void inspect(Text name, ChunkType type, std::span<const std::int64_t> shape, U bytes) {
        poll();
        auto lower = [](char c) { return c >= 'a' && c <= 'z'; };
        check(!name.empty() && name.size() <= 64 && lower(name.front()));
        for (char c : name)
            check(lower(c) || (c >= '0' && c <= '9') || c == '-' || c == '_');
        check(static_cast<unsigned>(type) < types.size(), incompatible);
        check(shape.size() <= limits.axes, limit);
        bool empty = false;
        for (auto axis : shape) {
            poll();
            check(axis >= 0);
            empty |= axis == 0;
        }
        U n = empty ? 0 : 8;
        if (!empty)
            for (auto axis : shape) {
                const auto extent = static_cast<U>(axis);
                check(n <= std::numeric_limits<U>::max() / extent);
                n *= extent;
            }
        check(n == bytes);
        check(n <= limits.chunk_bytes && n <= limits.total_bytes, limit);
        limits.total_bytes -= n;
    }
};
SourceDigest hash_bytes(std::span<const unsigned char> input, const Work& w) {
    boost::hash2::sha2_256 h;
    while (!input.empty()) {
        w.poll();
        const auto bytes = input.first(std::min<std::size_t>(65536, input.size()));
        h.update(bytes.data(), bytes.size());
        input = input.subspan(bytes.size());
    }
    SourceDigest result{};
    std::ranges::copy(h.result(), result.begin());
    return result;
}
std::vector<const CheckpointChunk*> ordered(std::span<const CheckpointChunk> chunks, Work& w) {
    w.count(chunks.size());
    w.reserve(chunks.size(), sizeof(const CheckpointChunk*));
    std::vector<const CheckpointChunk*> result;
    result.reserve(chunks.size());
    for (const auto& c : chunks) {
        w.inspect(c.name, c.dtype, c.shape, c.bytes.size());
        check(hash_bytes(c.bytes, w) == c.sha256);
        result.push_back(&c);
    }
    std::ranges::sort(result, [&](const auto* a, const auto* b) {
        w.poll();
        return a->name < b->name;
    });
    for (std::size_t i = 1; i < result.size(); ++i)
        check(result[i - 1]->name != result[i]->name);
    return result;
}
struct Sink {
    U remaining;
    std::string* output;
    void put(Text x) {
        check(x.size() <= remaining, limit);
        remaining -= x.size();
        if (output)
            output->append(x);
    }
    void number(U x) {
        std::array<char, 20> buf{};
        const auto result = std::to_chars(buf.data(), buf.data() + buf.size(), x);
        check(result.ec == std::errc{});
        put(Text(buf.data(), static_cast<std::size_t>(result.ptr - buf.data())));
    }
    void digest(const SourceDigest& hash) {
        std::array<char, 64> hex{};
        std::size_t i = 0;
        for (auto v : hash) {
            hex[i++] = digits[v >> 4U];
            hex[i++] = digits[v & 15U];
        }
        put(Text(hex.data(), hex.size()));
    }
};
NodeView field(NodeView node, Text name) {
    const auto child = node.find(name);
    check(child.has_value());
    return *child;
}
Text text(NodeView node) {
    const auto value = node.value();
    const auto* s = std::get_if<Text>(&value);
    check(s != nullptr);
    return *s;
}
U unsigned_number(NodeView node) {
    const auto value = node.value();
    if (const auto* u = std::get_if<U>(&value))
        return *u;
    const auto* i = std::get_if<std::int64_t>(&value);
    check(i && *i >= 0);
    return static_cast<U>(*i);
}
SourceDigest digest(NodeView node) {
    const auto s = text(node);
    check(s.size() == 64);
    SourceDigest result{};
    auto nibble = [](char c) {
        const auto i = digits.find(c);
        check(i != Text::npos);
        return i;
    };
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] = static_cast<unsigned char>(16 * nibble(s[2 * i]) + nibble(s[2 * i + 1]));
    return result;
}
} // namespace
numeric::Result<std::string> encode_manifest(const Fingerprints& ids,
                                             std::span<const CheckpointChunk> chunks,
                                             ManifestLimits limits,
                                             const std::stop_token& stop) noexcept {
    return attempt_manifest([&] {
        Work w{limits, stop};
        const auto sorted = ordered(chunks, w);
        auto emit = [&](Sink& out) {
            out.put(R"({"schema":"uvlas.checkpoint/1","byte_order":"little","fingerprints":{)");
            for (std::size_t i = 0; i < fields.size(); ++i) {
                if (i)
                    out.put(",");
                out.put("\"");
                out.put(fields[i]);
                out.put("\":\"");
                out.digest(ids[i]);
                out.put("\"");
            }
            out.put("},\"chunks\":[");
            for (const auto* c : sorted) {
                w.poll();
                if (c != sorted.front())
                    out.put(",");
                out.put("{\"name\":\"");
                out.put(c->name);
                out.put("\",\"dtype\":\"");
                out.put(types[static_cast<unsigned>(c->dtype)]);
                out.put("\",\"shape\":[");
                for (std::size_t i = 0; i < c->shape.size(); ++i) {
                    w.poll();
                    if (i)
                        out.put(",");
                    out.number(static_cast<U>(c->shape[i]));
                }
                out.put("],\"bytes\":");
                out.number(c->bytes.size());
                out.put(",\"sha256\":\"");
                out.digest(c->sha256);
                out.put("\"}");
            }
            out.put("]}");
        };
        Sink plan{limits.json.source, nullptr};
        emit(plan);
        const auto n = limits.json.source - plan.remaining;
        w.reserve(n);
        std::string result;
        check(n <= result.max_size(), limit);
        result.reserve(static_cast<std::size_t>(n));
        Sink sink{n, &result};
        emit(sink);
        check(sink.remaining == 0);
        w.poll();
        return result;
    });
}
numeric::Result<void> check_declaration(std::span<const std::byte> bytes,
                                        const SourceDigest& expected, ManifestLimits limits,
                                        const std::stop_token& stop) noexcept {
    return attempt_manifest([&] {
        Work w{limits, stop};
        w.poll();
        check(bytes.size() <= limits.json.source, limit);
        check(!bytes.empty());
        const auto observed =
            hash_bytes({reinterpret_cast<const unsigned char*>(bytes.data()), bytes.size()}, w);
        w.poll();
        check(expected == observed);
    });
}
numeric::Result<std::vector<ChunkSpec>> decode_manifest(const Fingerprints& ids,
                                                        std::span<const std::byte> bytes,
                                                        ManifestLimits limits,
                                                        const std::stop_token& stop) noexcept {
    return attempt_manifest([&] {
        Work w{limits, stop};
        w.poll();
        DocumentBudget budget{limits.storage};
        std::optional<InputDiagnostic> diagnostic;
        auto doc = read_document(bytes, {0}, Envelope::Checkpoint, limits.json, budget, diagnostic);
        w.poll();
        if (!doc) {
            if (diagnostic && diagnostic->reason == Reason::UnsupportedSchema)
                throw incompatible;
            if (doc.error().code == Code::Unsupported || doc.error().code == limit)
                throw doc.error().code;
            throw corrupt;
        }
        w.reserve(budget.charged);
        const auto root = *doc->root();
        check(text(field(root, "byte_order")) == "little", incompatible);
        const auto fp = field(root, "fingerprints");
        check(std::holds_alternative<ObjectTag>(fp.value()) && fp.size() == fields.size());
        for (std::size_t i = 0; i < fields.size(); ++i)
            check(digest(field(fp, fields[i])) == ids[i], incompatible);
        const auto list = field(root, "chunks");
        check(std::holds_alternative<ArrayTag>(list.value()));
        w.count(list.size());
        w.reserve(list.size(), sizeof(ChunkSpec));
        std::vector<ChunkSpec> specs;
        specs.reserve(list.size());
        for (auto entry = list.first(); entry; entry = entry->next()) {
            w.poll();
            check(std::holds_alternative<ObjectTag>(entry->value()) && entry->size() == 5);
            const auto name = text(field(*entry, "name"));
            check(name.size() <= 64);
            const auto kind = text(field(*entry, "dtype"));
            const auto t = std::ranges::find(types, kind);
            check(t != types.end(), incompatible);
            const auto shape = field(*entry, "shape");
            check(std::holds_alternative<ArrayTag>(shape.value()));
            check(shape.size() <= limits.axes, limit);
            w.reserve(shape.size(), sizeof(std::int64_t));
            w.reserve(name.size() + 1);
            ChunkSpec spec{std::string(name),
                           static_cast<ChunkType>(t - types.begin()),
                           {},
                           unsigned_number(field(*entry, "bytes")),
                           digest(field(*entry, "sha256"))};
            spec.shape.reserve(shape.size());
            for (auto axis = shape.first(); axis; axis = axis->next()) {
                w.poll();
                const auto v = read_index(*axis);
                check(v.has_value());
                spec.shape.push_back(*v);
            }
            w.inspect(name, spec.dtype, spec.shape, spec.bytes);
            specs.push_back(std::move(spec));
        }
        std::ranges::sort(specs, [&](const ChunkSpec& a, const ChunkSpec& b) {
            w.poll();
            return a.name < b.name;
        });
        for (std::size_t i = 1; i < specs.size(); ++i)
            check(specs[i - 1].name != specs[i].name);
        w.poll();
        return specs;
    });
}
numeric::Result<void> verify_chunks(std::span<const ChunkSpec> specs,
                                    std::span<const CheckpointChunk> chunks, ManifestLimits limits,
                                    const std::stop_token& stop) noexcept {
    return attempt_manifest([&] {
        Work w{limits, stop};
        w.poll();
        check(specs.size() == chunks.size());
        const auto sorted = ordered(chunks, w);
        for (std::size_t i = 0; i < specs.size(); ++i) {
            w.poll();
            const auto& s = specs[i];
            const auto& c = *sorted[i];
            check(c.name == s.name && c.dtype == s.dtype && c.shape == s.shape &&
                  c.bytes.size() == s.bytes && c.sha256 == s.sha256);
        }
    });
}
} // namespace uvlas::io
