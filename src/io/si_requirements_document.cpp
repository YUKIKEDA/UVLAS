#include "si_requirements_document.hpp"

#include "json_object_reader.hpp"
#include "si_case_detail.hpp"
#include "si_catalog_path.hpp"
#include "source_digest.hpp"

#include <algorithm>
#include <memory_resource>
#include <vector>

namespace uvlas::io::detail {
namespace {
using Code = core::FailureCode;
constexpr auto operation = core::Operation::PrepareModel;

[[noreturn]] void fail(Code code = Code::InvalidInput) {
    throw core::Failure{code, operation};
}
template <class T>
T get(core::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
template <class T>
T get(std::optional<T> value) {
    if (!value)
        fail();
    return std::move(*value);
}
std::string_view text(const InputObjectView& object, std::string_view name) {
    const auto node = get(object.find(name));
    return get(node.string());
}

SchemaDimension dimension(const InputObjectView& object) {
    const auto node = get(object.find("dimension"));
    const auto elements = get(node.array());
    if (elements.size() != 4)
        fail();
    SchemaDimension result{{0, 0, 0, 0}};
    for (std::size_t i = 0; i < 4; ++i) {
        const auto item = get(elements.at(static_cast<core::Index>(i)));
        if (const auto value = item.signed_integer(); value && std::in_range<std::int16_t>(*value))
            result.exponents[i] = static_cast<std::int16_t>(*value);
        else if (const auto positive = item.unsigned_integer();
                 positive && std::in_range<std::int16_t>(*positive))
            result.exponents[i] = static_cast<std::int16_t>(*positive);
        else
            fail();
    }
    return result;
}

// The native SI constructor also accepts non-JSON numeric spellings. The
// exchange format deliberately narrows those tokens before exact arithmetic.
void check_spelling(std::string_view token, bool integer) {
    const auto consume = [&](char c) {
        if (token.empty() || token.front() != c)
            return false;
        token.remove_prefix(1);
        return true;
    };
    const auto digits = [&] {
        const auto length = token.find_first_not_of("0123456789");
        if (length == 0)
            fail();
        if (token.empty())
            fail();
        token.remove_prefix(std::min(length, token.size()));
    };
    consume('-');
    if (!consume('0'))
        digits();
    if (!integer) {
        if (consume('.'))
            digits();
        if (consume('e') || consume('E')) {
            if (!consume('-'))
                consume('+');
            digits();
        }
    }
    if (!token.empty())
        fail();
}

SiExactInput number(const InputObjectView& object, std::string_view field, std::uint64_t cap,
                    SiDocumentDiagnostic& diagnostic) {
    diagnostic.field = field;
    const auto node = get(object.find(field));
    const auto bounded = [&](std::string_view token, bool integer) {
        if (token.size() > cap)
            fail(Code::ResourceExceeded);
        check_spelling(token, integer);
        return token;
    };
    if (const auto value = node.string())
        return SiDecimalInput{bounded(*value, false)};
    const auto pair = get(node.object());
    if (pair.size() != 2)
        fail();
    return SiRationalInput{bounded(text(pair, "numerator"), true),
                           bounded(text(pair, "denominator"), true)};
}

struct Located {
    std::string_view path;
    core::Index index{};
    bool matched = false;
};
} // namespace

core::Result<SiCase> convert_using_si_document(const SchemaCase& schema,
                                               std::span<const std::byte> bytes,
                                               const SiCatalog& catalog, const InputLimits& input,
                                               const SiLimits& limits, core::ResourcePlan& plan,
                                               SiDocumentDiagnostic& diagnostic,
                                               SiDiagnostic& numeric) noexcept {
    diagnostic = {};
    numeric.reset();
    const auto stop = limits.stop();
    return core::guard_entry(operation, Code::InvalidInput, {}, [&]() -> core::Result<SiCase> {
        try {
            const auto poll = [&] {
                if (stop.stop_requested())
                    fail(Code::Cancelled);
            };
            poll();
            if (bytes.size() >= 3 && bytes[0] == std::byte{0xef} && bytes[1] == std::byte{0xbb} &&
                bytes[2] == std::byte{0xbf})
                fail();
            const auto* source = SiFactory::storage(catalog);
            if (!source || !source->identity)
                fail();
            const auto& original = source->identity->source;
            std::optional<InputDiagnostic> syntax;
            auto parsed = read_json_object(bytes, SourceId{1}, input, plan, syntax, stop);
            if (!parsed) {
                if (syntax)
                    diagnostic.byte = syntax->byte_offset;
                return std::unexpected(parsed.error());
            }
            const auto root = get(parsed->view()).root;
            const auto object = get(root.object());
            if (object.size() != 4)
                fail();
            diagnostic.field = "schema";
            if (text(object, "schema") != "uvlas.si-requirements/1")
                fail(Code::Unsupported);
            diagnostic.field = "source_byte_count";
            const auto count_node = get(object.find("source_byte_count"));
            if (get(count_node.unsigned_integer()) != original.byte_count)
                fail();
            diagnostic.field = "source_sha256";
            if (get(decode_source_digest(text(object, "source_sha256"))) != original.digest)
                fail();
            diagnostic.field = "quantities";
            const auto quantity_node = get(object.find("quantities"));
            const auto quantities = get(quantity_node.array());
            const auto count = get(catalog.size());
            if (!std::cmp_equal(quantities.size(), count))
                fail();
            if (count > get(limits.get(SiQuota::Quantities)))
                fail(Code::ResourceExceeded);
            const auto path_cap = get(limits.get(SiQuota::DiagnosticPathBytes));
            auto sorted = get(plan.allocate<Located>(quantities.size(), operation));
            auto entries = sorted.values();
            for (core::Index i = 0; i < quantities.size(); ++i) {
                poll();
                diagnostic.row = static_cast<std::uint64_t>(i);
                diagnostic.field = {};
                const auto node = get(quantities.at(i));
                const auto row = get(node.object());
                diagnostic.field = "path";
                const auto key = text(row, "path");
                if (key.size() > path_cap)
                    fail(Code::ResourceExceeded);
                entries[static_cast<std::size_t>(i)] = {key, i};
            }
            std::ranges::sort(entries, [&](const Located& a, const Located& b) {
                poll();
                return a.path == b.path ? a.index < b.index : a.path < b.path;
            });
            diagnostic.row.reset();
            diagnostic.field = "quantities";
            const auto capacity = get(
                core::checked_byte_count(quantities.size(), sizeof(SiRequirementRow), operation));
            constexpr auto padding = alignof(SiRequirementRow) - 1;
            if (capacity >
                static_cast<std::size_t>(std::numeric_limits<core::Index>::max()) - padding)
                fail(Code::ResourceExceeded);
            auto storage = get(
                plan.allocate<std::byte>(static_cast<core::Index>(capacity + padding), operation));
            std::pmr::monotonic_buffer_resource arena{storage.values().data(), storage.size(),
                                                      std::pmr::null_memory_resource()};
            std::pmr::vector<SiRequirementRow> rows{&arena};
            rows.reserve(entries.size());
            core::PlannedBuffer<char> missing;
            std::uint64_t omissions = 0;
            for (std::uint64_t i = 0; i < count; ++i) {
                poll();
                diagnostic.pointer = {};
                diagnostic.row.reset();
                diagnostic.field = "quantities";
                diagnostic.pointer = get(si_catalog_path(catalog, i, path_cap, plan, stop));
                const std::string_view key{diagnostic.pointer.values().data(),
                                           diagnostic.pointer.size()};
                const auto found = std::ranges::lower_bound(entries, key, {}, &Located::path);
                if (found == entries.end() || found->path != key) {
                    if (++omissions == 1)
                        missing = std::move(diagnostic.pointer);
                    continue;
                }
                found->matched = true;
                diagnostic.field = "path";
                if (found + 1 != entries.end() && (found + 1)->path == key) {
                    diagnostic.row = static_cast<std::uint64_t>((found + 1)->index);
                    fail();
                }
                diagnostic.row = static_cast<std::uint64_t>(found->index);
                const auto node = get(quantities.at(found->index));
                const auto row = get(node.object());
                if (row.size() > 5) {
                    diagnostic.field = {};
                    fail();
                }
                const auto entry = get(catalog.entry(i));
                diagnostic.field = "dimension";
                const auto dimensions = dimension(row);
                if (!(entry.recipe.dimensions == dimensions))
                    fail();
                const auto exact = [&](std::string_view field) {
                    return number(row, field, input.maximum_decimal_token_bytes, diagnostic);
                };
                rows.push_back({entry.key,
                                {exact("si_scale"), dimensions},
                                exact("absolute"),
                                exact("relative")});
            }
            if (omissions != 0) {
                // Report the request row in source order, independent of sorting.
                // A missing Case field is unambiguous only for a single omission.
                diagnostic = {};
                diagnostic.field = "path";
                for (const auto& entry : entries) {
                    poll();
                    const auto index = static_cast<std::uint64_t>(entry.index);
                    if (!entry.matched && (!diagnostic.row || index < *diagnostic.row))
                        diagnostic.row = index;
                }
                if (omissions == 1)
                    diagnostic.pointer = std::move(missing);
                fail();
            }
            diagnostic = {};
            const auto request = make_si_request(catalog, rows, limits, plan, &numeric);
            auto result =
                request ? convert_case_to_si(schema, catalog, *request, limits, plan, &numeric)
                        : core::Result<SiCase>{std::unexpected(request.error())};
            if (!result) {
                if (const auto path = numeric.path()) {
                    const auto found = std::ranges::lower_bound(entries, *path, {}, &Located::path);
                    if (found != entries.end() && found->path == *path)
                        diagnostic.row = static_cast<std::uint64_t>(found->index);
                }
            }
            return result;
        } catch (const core::Failure& failure) {
            return std::unexpected(failure);
        }
    });
}
} // namespace uvlas::io::detail
