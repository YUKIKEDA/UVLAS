#include "io/si_map.hpp"

#include "numeric/owned_array.hpp"

#include <algorithm>
#include <charconv>
#include <limits>
#include <new>
#include <utility>

namespace uvlas::io {
namespace map_detail {
using numeric::Code;
using Size = std::size_t;
using Text = std::string_view;
constexpr auto invalid = Code::InvalidInput;
constexpr auto exhausted = Code::ResourceExceeded;

namespace {
void check(bool condition) {
    if (!condition)
        throw invalid;
}
void admit(bool condition) {
    if (!condition)
        throw exhausted;
}
void debit(std::uint64_t& remaining, std::uint64_t count) {
    admit(count <= remaining);
    remaining -= count;
}
Text string(NodeView node) {
    auto value = node.value();
    auto ptr = std::get_if<Text>(&value);
    check(ptr != nullptr);
    return *ptr;
}
NodeView require_field(NodeView object, Text name) {
    auto field = object.find(name);
    check(field.has_value());
    return *field;
}
template <class T>
bool is(NodeView node) {
    return std::holds_alternative<T>(node.value());
}
bool matches_digest(Text text, const SourceDigest& digest) {
    constexpr Text hex = "0123456789abcdef";
    if (text.size() != 64)
        return false;
    for (Size i = 0; i < digest.size(); ++i) {
        if (text[2 * i] != hex[digest[i] / 16] || text[2 * i + 1] != hex[digest[i] % 16])
            return false;
    }
    return true;
}
// Compare the canonical escape of the key directly; no temporary decoded path.
bool matches_key(Text encoded, Text key) {
    for (char c : key) {
        if (c == '~' || c == '/') {
            if (!encoded.starts_with(c == '~' ? "~0" : "~1"))
                return false;
            encoded.remove_prefix(2);
        } else {
            if (!encoded.starts_with(c))
                return false;
            encoded.remove_prefix(1);
        }
    }
    return encoded.empty();
}
Dimension read_dimension(NodeView array) {
    Dimension result{};
    check(is<ArrayTag>(array) && array.size() == result.size());
    Size i = 0;
    for (auto node = array.first(); node; node = node->next()) {
        auto value = node->value();
        if (auto* n = std::get_if<std::int64_t>(&value)) {
            check(std::in_range<std::int16_t>(*n));
            result[i] = static_cast<std::int16_t>(*n);
        } else {
            auto* u = std::get_if<std::uint64_t>(&value);
            check(u && std::in_range<std::int16_t>(*u));
            result[i] = static_cast<std::int16_t>(*u);
        }
        ++i;
    }
    return result;
}
} // namespace

class Builder {
    SiMapLimits limits_;
    DocumentBudget& budget_;
    std::stop_token cancel_;
    SiMapIssue& issue_;
    std::span<const SiTarget> targets_;
    std::unique_ptr<Size[]> slots_;
    Size capacity_ = 0;
    std::uint64_t characters_ = 0;

    void poll() const {
        if (cancel_.stop_requested())
            throw Code::Cancelled;
    }
    void work(std::uint64_t count = 1) {
        debit(limits_.work, count);
    }
    void retain(Text text) {
        debit(limits_.text_bytes, text.size());
        work(text.size());
        admit(text.size() <= INT64_MAX - characters_);
        characters_ += text.size();
    }
    void fits(std::uint64_t bytes) const {
        admit(budget_.charged <= budget_.capacity && bytes <= budget_.capacity - budget_.charged);
    }
    NodeView resolve(NodeView node, Text path) {
        check(path.starts_with('/'));
        while (!path.empty()) {
            path.remove_prefix(1);
            const Text token = path.substr(0, path.find('/'));
            path.remove_prefix(token.size());
            auto next = node.first();
            if (is<ArrayTag>(node)) {
                check(!token.empty() && (token.size() == 1 || token.front() != '0'));
                Size index{};
                const auto end = token.data() + token.size();
                const auto converted = std::from_chars(token.data(), end, index);
                check(converted.ec == std::errc{} && converted.ptr == end && index < node.size());
                work(index + 1);
                while (index) {
                    next = next->next();
                    --index;
                }
            } else {
                check(is<ObjectTag>(node));
                while (next) {
                    auto key = *next->key();
                    work(key.size() + 1);
                    if (matches_key(token, key))
                        break;
                    next = next->next();
                }
            }
            check(next.has_value());
            node = *next;
        }
        return node;
    }
    Size locate(Text path) {
        work(path.size());
        // Fixed byte order keeps probe costs independent of std::hash and host.
        std::uint64_t hash = 14695981039346656037ULL;
        for (char c : path)
            hash = (hash ^ static_cast<unsigned char>(c)) * 1099511628211ULL;
        Size index = static_cast<Size>(hash % capacity_);
        while (slots_[index]) {
            work();
            const auto existing = targets_[slots_[index] - 1].pointer;
            if (existing.size() == path.size()) {
                work(path.size());
                if (existing == path)
                    break;
            }
            index = (index + 1) % capacity_;
        }
        return index;
    }
    void insert(NodeView root, Size i) {
        poll();
        issue_.field = SiField::Target;
        issue_.target = i;
        const auto& target = targets_[i];
        admit(target.pointer.size() <= limits_.pointer_bytes);
        work(target.pointer.size());
        auto field = resolve(root, target.pointer);
        check(field == target.field);
        check(is<std::int64_t>(field) || is<std::uint64_t>(field) || is<DecimalToken>(field) ||
              (is<ObjectTag>(field) && field.size() == 2 &&
               is<Text>(require_field(field, "numerator")) &&
               is<Text>(require_field(field, "denominator"))));
        auto slot = locate(target.pointer);
        check(slots_[slot] == 0);
        slots_[slot] = i + 1;
        issue_.target.reset();
    }
    NodeView read_field(NodeView row, SiField field, Text key) {
        issue_.field = field;
        issue_.request_node = row.ordinal();
        const auto node = require_field(row, key);
        issue_.request_node = node.ordinal();
        return node;
    }
    SiLiteral literal(NodeView node, bool positive) {
        SiLiteral value;
        if (is<Text>(node)) {
            const auto text = string(node);
            retain(text);
            value = DecimalLiteral{text};
        } else {
            check(is<ObjectTag>(node) && node.size() == 2);
            const auto n = string(require_field(node, "numerator"));
            const auto d = string(require_field(node, "denominator"));
            retain(n);
            retain(d);
            value = RequirementFraction{n, d};
        }
        const auto sign = requirement_sign(value, limits_.literal);
        if (!sign)
            throw sign.error().code;
        check(positive ? *sign > 0 : *sign >= 0);
        return value;
    }
    void accept(NodeView row, SiRow* pending) {
        poll();
        work();
        issue_.field = SiField::Quantities;
        issue_.request_node = row.ordinal();
        check(is<ObjectTag>(row));
        const auto path = string(read_field(row, SiField::Path, "path"));
        admit(path.size() <= limits_.pointer_bytes);
        const auto index = slots_[locate(path)];
        check(index != 0);
        issue_.target = index - 1;
        issue_.field = SiField::Quantities;
        issue_.request_node = row.ordinal();
        check(row.size() == 5);
        auto& result = pending[index - 1];
        check(result.pointer.empty());
        retain(path);
        result.pointer = path;
        result.field_ordinal = targets_[index - 1].field.ordinal();
        result.dimension = read_dimension(read_field(row, SiField::Exponents, "dimension"));
        check(result.dimension == targets_[index - 1].dimension);
        result.scale = literal(read_field(row, SiField::Scale, "si_scale"), true);
        result.absolute = literal(read_field(row, SiField::Absolute, "absolute"), false);
        result.relative = literal(read_field(row, SiField::Relative, "relative"), false);
        issue_.target.reset();
    }
    SiRows own(InputDocument::Identity identity, const SiRow* pending) {
        const Size count = targets_.size();
        auto remaining = limits_.owned_bytes;
        debit(remaining, sizeof(SiRows));
        debit(remaining, count * sizeof(SiRow));
        debit(remaining, characters_);
        const auto bytes = limits_.owned_bytes - remaining;
        admit(std::in_range<Size>(characters_) && bytes <= INT64_MAX);
        fits(bytes);
        SiRows result(identity);
        result.count_ = count;
        result.rows_ = numeric::owned_array<SiRow>(count);
        budget_.charged += sizeof(SiRows) + count * sizeof(SiRow);
        if (characters_) {
            result.text_ = numeric::owned_array<char>(static_cast<Size>(characters_));
            budget_.charged += characters_;
        }
        auto* cursor = result.text_.get();
        auto copy = [&](Text text) {
            Text owned{cursor, text.size()};
            cursor = std::copy(text.begin(), text.end(), cursor);
            return owned;
        };
        auto token = [&](SiLiteral value) -> SiLiteral {
            if (auto* d = std::get_if<DecimalLiteral>(&value))
                return DecimalLiteral{copy(d->spelling)};
            const auto f = std::get<RequirementFraction>(value);
            return RequirementFraction{copy(f.numerator), copy(f.denominator)};
        };
        for (Size i = 0; i < count; ++i) {
            poll();
            const auto& row = pending[i];
            result.rows_[i] = {copy(row.pointer),   row.dimension,       token(row.scale),
                               token(row.absolute), token(row.relative), row.field_ordinal};
        }
        return result;
    }

public:
    Builder(SiMapLimits limits, DocumentBudget& budget, std::stop_token cancel, SiMapIssue& issue,
            std::span<const SiTarget> targets) noexcept
        : limits_(limits), budget_(budget), cancel_(cancel), issue_(issue), targets_(targets) {}
    SiRows run(const InputDocument& source, const InputDocument& requirements) {
        poll();
        const auto original = source.identity(), request = requirements.identity();
        check(original && request && original->envelope == Envelope::Case &&
              request->envelope == Envelope::SiRequirements);
        const auto root = *requirements.root();
        const auto count_value = read_field(root, SiField::ByteCount, "source_byte_count").value();
        auto* count = std::get_if<std::uint64_t>(&count_value);
        check(count && *count == original->bytes);
        check(matches_digest(string(read_field(root, SiField::Hash, "source_sha256")),
                             original->digest));
        const auto rows = read_field(root, SiField::Quantities, "quantities");
        check(is<ArrayTag>(rows));
        const Size n = targets_.size();
        admit(n <= limits_.rows && rows.size() <= limits_.rows);
        admit(n <= (SIZE_MAX - 1) / 2 && n <= INT64_MAX / sizeof(SiRow));
        capacity_ = 2 * n + 1;
        admit(capacity_ <= INT64_MAX / sizeof(Size));
        admit(n <= SIZE_MAX / sizeof(SiRow) &&
              capacity_ <= (SIZE_MAX - n * sizeof(SiRow)) / sizeof(Size));
        const auto scratch = n * sizeof(SiRow) + capacity_ * sizeof(Size);
        admit(scratch <= limits_.scratch_bytes && scratch <= INT64_MAX);
        fits(scratch);
        slots_ = numeric::owned_array<Size>(capacity_);
        budget_.charged += capacity_ * sizeof(Size);
        auto pending = numeric::owned_array<SiRow>(n);
        budget_.charged += n * sizeof(SiRow);
        for (Size i = 0; i < n; ++i)
            insert(*source.root(), i);
        for (auto row = rows.first(); row; row = row->next())
            accept(*row, pending.get());
        issue_.field = SiField::Quantities;
        issue_.request_node = rows.ordinal();
        for (Size i = 0; i < n; ++i)
            if (pending[i].pointer.empty()) {
                issue_.target = i;
                throw invalid;
            }
        poll();
        return own(*original, pending.get());
    }
};
} // namespace map_detail

numeric::Result<SiRows> match_si_rows(const InputDocument& source,
                                      const InputDocument& requirements,
                                      std::span<const SiTarget> targets, SiMapLimits limits,
                                      DocumentBudget& budget, std::stop_token cancel,
                                      std::optional<SiMapIssue>& diagnostic) noexcept {
    diagnostic.reset();
    SiMapIssue issue{};
    numeric::Code code = numeric::Code::InvalidInput;
    try {
        return map_detail::Builder{limits, budget, cancel, issue, targets}.run(source,
                                                                               requirements);
    } catch (numeric::Code failure) {
        code = failure;
    } catch (const std::bad_alloc&) {
        code = numeric::Code::ResourceExceeded;
    } catch (...) {
        code = numeric::Code::InvalidInput;
    }
    if (issue.target) {
        const auto text = targets[*issue.target].pointer;
        if (text.size() <= limits.diagnostic_bytes && budget.charged <= budget.capacity &&
            text.size() <= budget.capacity - budget.charged) {
            try {
                issue.path = numeric::owned_array<char>(text.size());
                budget.charged += text.size();
                issue.length = text.size();
                std::copy(text.begin(), text.end(), issue.path.get());
            } catch (...) {
                issue.path_omitted = true;
            }
        } else
            issue.path_omitted = true;
    }
    diagnostic.emplace(std::move(issue));
    return std::unexpected(numeric::Failure{code, "si.requirements"});
}
} // namespace uvlas::io
