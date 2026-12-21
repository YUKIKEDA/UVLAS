#include "io/checkpoint_fields.hpp"

#include "io/external_detail.hpp"
#include "io/static_input.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <numeric>

namespace uvlas::io::checkpoint_detail {
namespace {
using numeric::Code;
using U = std::uint64_t;
using Text = std::string_view;
void check(bool ok, Code code = Code::InvalidInput) {
    if (!ok)
        throw code;
}
void take(U& cap, U amount) {
    check(amount <= cap, Code::ResourceExceeded);
    cap -= amount;
}
void poll(const std::stop_token& stop) {
    check(!stop.stop_requested(), Code::Cancelled);
}
template <class T, class F>
numeric::Result<T> guarded(F&& run) noexcept try {
    return run();
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "checkpoint.fields"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "checkpoint.fields"));
} catch (const std::length_error&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "checkpoint.fields"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::InvalidInput, "checkpoint.fields"));
}
template <class T>
T unwrap(numeric::Result<T> value) {
    if (!value)
        throw value.error().code;
    return std::move(*value);
}
template <class Sink>
struct Encoder {
    Sink append;
    void word(U value, std::size_t width = 8) {
        std::array<char, 8> buffer{};
        for (std::size_t i = 0; i < width; ++i) {
            buffer[i] = static_cast<char>(value & 255U);
            value >>= 8;
        }
        append(Text{buffer.data(), width});
    }
    void frame(Text value) {
        word(value.size());
        append(value);
    }
    void rational(const SiRecipe& value, ExactLimits limits) {
        const auto q = unwrap(value.materialize(limits));
        frame(numerator(q).str());
        frame(denominator(q).str());
    }
};
template <class Write>
std::string encode(const FieldCatalog& catalog, RequirementLimits limits,
                   const std::stop_token& stop, Write write) {
    const auto rows = catalog.quantities();
    check(rows.size() <= limits.rows, Code::ResourceExceeded);
    take(limits.work, rows.size());
    std::vector<std::size_t> order(rows.size());
    std::iota(order.begin(), order.end(), std::size_t{0});
    // Restart declaration quantities describe the optional cross-environment
    // acceptance test, not the saved run. They are matched before this call.
    std::erase_if(order, [&](auto i) {
        poll(stop);
        return rows[i].pointer.starts_with("/restart/");
    });
    std::sort(order.begin(), order.end(), [&](auto a, auto b) {
        poll(stop);
        auto x = rows[a].pointer, y = rows[b].pointer;
        take(limits.work, 1);
        take(limits.work, std::min(x.size(), y.size()));
        return x < y;
    });
    std::string result;
    const auto capacity = std::min<U>(limits.bytes, result.max_size());
    U remaining = capacity;
    // Count, then emit with one exact reservation. No copies of the
    // source model or decimal spellings are included in the output.
    for (bool emit : {false, true}) {
        Encoder out{[&](Text data) {
            take(remaining, data.size());
            if (emit)
                result.append(data);
        }};
        out.word(order.size());
        for (auto i : order) {
            poll(stop);
            const auto& row = rows[i];
            out.frame(row.pointer);
            for (auto d : row.dimension)
                out.word(static_cast<std::uint16_t>(d), 2);
            write(i, row, out);
        }
        if (!emit) {
            remaining = capacity - remaining;
            result.reserve(static_cast<std::size_t>(remaining));
        }
    }
    poll(stop);
    check(remaining == 0, Code::StaleGeneration);
    return result;
}
} // namespace
numeric::Result<SourceDigest> frame_group(Group group, U version, std::span<const Record> records,
                                          FrameLimits limits,
                                          const std::stop_token& stop) noexcept {
    return guarded<SourceDigest>([&] {
        constexpr std::array<Text, 7> groups{"model",     "basis",     "material", "constraint",
                                             "algorithm", "precision", "version"};
        poll(stop);
        const auto index = static_cast<std::size_t>(group);
        check(index < groups.size());
        check(records.size() <= limits.records, Code::ResourceExceeded);
        boost::hash2::sha2_256 hash;
        Encoder out{[&](Text data) {
            take(limits.bytes, data.size());
            while (!data.empty()) {
                poll(stop);
                const auto part = data.substr(0, 65536);
                hash.update(part.data(), part.size());
                data.remove_prefix(part.size());
            }
        }};
        out.frame("uvlas.checkpoint.fingerprint");
        out.frame(groups[index]);
        out.word(version);
        out.word(records.size());
        Text previous;
        for (const auto& record : records) {
            poll(stop);
            check(record.key.size() <= limits.bytes, Code::ResourceExceeded);
            check(previous < record.key &&
                  std::ranges::all_of(
                      record.key, [](char c) { return static_cast<unsigned char>(c) < 128; }));
            previous = record.key;
            out.frame(record.key);
            out.frame(record.value);
        }
        poll(stop);
        SourceDigest digest{};
        const auto result = hash.result();
        std::ranges::copy(result, digest.begin());
        return digest;
    });
}
numeric::Result<Record> analysis_kind(const FieldCatalog& catalog) noexcept {
    return guarded<Record>([&] {
        const auto root = schema_detail::ExternalAccess::root(catalog);
        const auto kind = schema_detail::tag(schema_detail::field(root, "analysis"));
        for (Text label : {"static", "transient", "flutter"})
            if (kind == label)
                return Record{"analysis.kind", label};
        throw Code::Unsupported;
    });
}
numeric::Result<std::string> si_requirements(const StaticInput& input, RequirementLimits limits,
                                             const std::stop_token& stop) noexcept {
    return guarded<std::string>([&] {
        poll(stop);
        const auto& catalog = input.catalog();
        const auto& values = input.plate().input().data().quantities;
        check(catalog.identity() && values.size() == catalog.quantities().size(),
              Code::StaleGeneration);
        return encode(catalog, limits, stop, [&](auto i, const SiTarget& target, auto& out) {
            const auto& q = values[i];
            check(q.field == target.field.ordinal() && q.scale.dimension() == target.dimension,
                  Code::StaleGeneration);
            for (auto* v : {&q.scale, &q.absolute, &q.relative})
                out.rational(*v, limits.each);
        });
    });
}
numeric::Result<std::string> si_requirements(const FieldCatalog& catalog, const SiRows& matched,
                                             TokenLimits tokens, RequirementLimits limits,
                                             const std::stop_token& stop) noexcept {
    return guarded<std::string>([&] {
        poll(stop);
        const auto a = catalog.identity(), b = matched.source();
        check(a && b && a->source.value == b->source.value && a->bytes == b->bytes &&
                  a->digest == b->digest && catalog.quantities().size() == matched.rows().size(),
              Code::StaleGeneration);
        return encode(catalog, limits, stop, [&](auto i, const SiTarget& target, auto& out) {
            const auto& q = matched.rows()[i];
            check(q.field_ordinal == target.field.ordinal() && q.dimension == target.dimension &&
                      q.pointer == target.pointer,
                  Code::StaleGeneration);
            for (auto* v : {&q.scale, &q.absolute, &q.relative})
                out.rational(unwrap(SiRecipe::requirement(
                                 *v, v == &q.scale ? q.dimension : Dimension{}, tokens)),
                             limits.each);
        });
    });
}
} // namespace uvlas::io::checkpoint_detail
