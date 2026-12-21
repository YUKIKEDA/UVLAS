#include "io/schema_detail.hpp"

#include <algorithm>
#include <charconv>
#include <cstring>
#include <tuple>
#include <utility>

namespace uvlas::io::schema_detail {
namespace {
#include "schema_table.inc"
static_assert(std::size(records) == 196 && std::size(fields) == 822);

bool contains(Text choices, Text value) {
    while (true) {
        auto sep = choices.find(',');
        if (choices.substr(0, sep) == value)
            return true;
        if (sep == Text::npos)
            return false;
        choices.remove_prefix(sep + 1);
    }
}
const Record& select(Text family, NodeView node) {
    check(is<ObjectTag>(node));
    for (auto& r : records) {
        if (r.family != family)
            continue;
        if (r.selector.empty())
            return r;
        auto choice =
            r.selector == "target.kind" ? tag(field(node, "target")) : tag(node, r.selector);
        if (contains(r.choices, choice))
            return r;
    }
    throw Code::InvalidInput;
}
Size extent(Text size, Context ctx) {
    if (size == "n")
        return ctx.extent;
    if (size == "k")
        return 3;
    check(size.size() == 1 && size[0] >= '1' && size[0] <= '9');
    return static_cast<Size>(size[0] - '0');
}
Text argument(Text kind) {
    return kind.substr(kind.find('<') + 1, kind.size() - kind.find('<') - 2);
}
Text pop(Text& args) {
    auto split = args.rfind(',');
    check(split != Text::npos);
    auto last = args.substr(split + 1);
    args = args.substr(0, split);
    return last;
}
struct Id {
    Text family;
    std::uint64_t number;
    NodeView value, parent;
    bool rigid;
    auto key() const {
        return std::pair{family, number};
    }
};
void shape(const Record& r, NodeView node) {
    auto family = r.family;
    auto count = [&](Text key) {
        auto v = field(node, key);
        check(is<ArrayTag>(v));
        return v.size();
    };
    if (family == "Joint" && r.variant == "weld") {
        check(node.find("first_end").has_value() == (tag(field(node, "first")) == "beam"));
        check(node.find("second_end").has_value() == (tag(field(node, "second")) == "beam"));
    }
    if (family == "Case") {
        bool transient = tag(field(node, "analysis")) == "transient";
        bool initial = node.find("initial").has_value(), restart = node.find("restart").has_value();
        check(transient ? initial != restart : !initial);
    }
    if (family == "Geometry" && (r.variant == "pg" || r.variant == "surface_graph"))
        check(count("domain") >= 3);
    if (family == "Boundary")
        check(count("vertices") >= 2);
    if (family == "ReferenceGeometry" && r.variant == "fit")
        check(count("conversion_observations") > 0);
    if (family == "Shell")
        check(count("layers") > 0);
    if (family == "Joint" && r.variant == "adhesive")
        check(count("mapping") > 0);
    if (family == "TraceMap")
        check(count("domain") >= 3);
    if (family == "Support" && r.variant != "elastic")
        check(count("components") > 0);
    if (family == "Ledger" && r.variant == "replace")
        check(count("replaced") > 0);
    if (family == "AeroSurface")
        check(count("chord") >= 2 && count("span") >= 2);
    if (family == "EdgePairing")
        check(count("knots") >= 2);
    if (family == "MaterialMap")
        check(count("pieces") > 0);
    if (family == "Analysis" && r.variant != "static")
        check(count("intervals") > 0);
    if (family == "Analysis" && r.variant == "flutter")
        check(count("branches") > 0);
    if (family == "Association")
        check(count("physical_observations") > 0);
    if (family == "Coverage")
        check(count("branches") > 0 && count("mode_observations") > 0);
    if (family == "Restart")
        check((count("budget") == 0) == (tag(node, "compatibility") == "same_environment_bitwise"));
    if (family == "Observation" && r.variant == "aero")
        check(count("surfaces") > 0);
    if (family == "Observation" && r.variant == "mode")
        check(count("targets") > 0 && count("points") > 0);
    if (family == "ErrorGroup" && r.variant == "required")
        check(count("covers") > 0);
    if (family == "Numerics")
        check(count("scales") > 0 && count("error_groups") > 0);
    if (family == "EigenCluster")
        check(count("members") ==
              static_cast<std::uint64_t>(integer(field(node, "expected_dimension"))));
    if (family == "TimeSeries" && r.variant == "pchip")
        check(count("times") >= 2 && count("times") == count("values"));
    if (family == "TimeSeries" && r.variant == "polynomial")
        check(count("coefficients") > 0);
    if (family == "Planes" && r.variant == "two_word")
        check(count("high") == count("low"));
    if (family == "Thickness")
        check(count("vertices") >= 3 && count("vertices") == count("values"));
    if (family == "ComparisonReference" && r.variant == "file")
        check(count("columns") > 0 && count("columns") == count("uncertainty"));
    if (family == "Expression")
        check(count("nodes") > 0);
    if (family == "AeroSurface" && node.find("edge_pairing"))
        check(tag(field(node, "attachment")) != "structural");
}
} // namespace

class Scan {
    CatalogLimits limits_;
    DocumentBudget& budget_;
    std::stop_token cancel_;
    std::optional<CatalogIssue>& issue_;
    FieldCatalog result_;
    std::vector<Id> ids_, refs_;
    std::unique_ptr<char[]> path_;
    Size capacity_{}, used_{}, depth_{}, total_{}, count_{}, definitions_{}, references_{};
    // The first pass validates all shapes and counts every entry. Only then
    // can the second pass write pointers into fixed, stable storage.
    bool writing_{};

    void step() {
        if (cancel_.stop_requested())
            throw Code::Cancelled;
        admit(limits_.work != 0);
        --limits_.work;
    }
    template <class T>
    void reserve(std::vector<T>& values, Size n) {
        admit(n <= (budget_.capacity - budget_.charged) / sizeof(T) && n <= values.max_size());
        values.reserve(n);
        admit(values.capacity() <= (budget_.capacity - budget_.charged) / sizeof(T));
        budget_.charged += values.capacity() * sizeof(T);
    }
    std::unique_ptr<char[]> buffer(Size n) {
        admit(n <= budget_.capacity - budget_.charged);
        auto storage = std::make_unique<char[]>(n);
        budget_.charged += n;
        return storage;
    }
    Size push(Text key) {
        auto prefix = used_;
        admit(used_ < capacity_ && key.size() < capacity_ - used_);
        path_[used_++] = '/';
        std::memcpy(path_.get() + used_, key.data(), key.size());
        used_ += key.size();
        return prefix;
    }
    Size push(Size i) {
        char digits[32];
        auto last = std::to_chars(digits, digits + sizeof(digits), i);
        check(last.ec == std::errc{});
        return push(Text{digits, static_cast<Size>(last.ptr - digits)});
    }
    void quantity(NodeView node, Dimension dim, bool rational) {
        if (!writing_) {
            if (rational) {
                check(is<ObjectTag>(node) && node.size() == 2);
                auto valid =
                    SiRecipe::make(CaseFraction{tag(node, "numerator"), tag(node, "denominator")},
                                   Units{}, dim, limits_.token);
                if (!valid)
                    throw valid.error().code;
            } else {
                auto v = node.value();
                if (auto t = std::get_if<DecimalToken>(&v)) {
                    auto valid = requirement_sign(DecimalLiteral{t->spelling}, limits_.token);
                    if (!valid)
                        throw valid.error().code;
                } else {
                    char digits[32];
                    auto validate = [&](auto number) {
                        auto result = std::to_chars(digits, digits + sizeof(digits), number);
                        check(result.ec == std::errc{});
                        auto length = static_cast<Size>(result.ptr - digits);
                        admit(length <= limits_.token.bytes &&
                              length - (digits[0] == '-' ? 1U : 0U) <= limits_.token.digits);
                    };
                    if (auto p = std::get_if<std::uint64_t>(&v))
                        validate(*p);
                    else if (auto i = std::get_if<std::int64_t>(&v)) {
                        if (!*i)
                            admit(limits_.token.bytes >= 2);
                        validate(*i);
                    } else
                        throw Code::InvalidInput;
                }
            }
            admit(count_ < limits_.quantities && used_ <= limits_.total_path_bytes - total_ &&
                  used_ <= SIZE_MAX - total_);
            ++count_;
        } else {
            auto start = result_.paths_.get() + total_;
            std::memcpy(start, path_.get(), used_);
            result_.targets_.push_back({node, {start, used_}, dim});
        }
        total_ += used_;
    }
    void link(NodeView node, NodeView owner, Text space, bool define, bool rigid) {
        auto id = read_id(node);
        check(id.has_value());
        if (!writing_) {
            auto& n = define ? definitions_ : references_;
            admit(n < (define ? limits_.entities : limits_.references));
            ++n;
        } else
            (define ? ids_ : refs_).push_back({space, *id, node, owner, rigid});
    }
    // File acquisition follows FD order even when the JSON members were reordered.
    void files(NodeView node, Text type) {
        step();
        if (type.starts_with("List<")) {
            for (auto it = node.first(); it; it = it->next())
                files(*it, argument(type));
        } else if (type.starts_with("FileRef<")) {
            SourceDigest digest{};
            auto hex = tag(node, "sha256");
            for (auto& b : digest) {
                auto parsed = std::from_chars(hex.data(), hex.data() + 2, b, 16);
                check(parsed.ec == std::errc{} && parsed.ptr == hex.data() + 2);
                hex.remove_prefix(2);
            }
            result_.files_.push_back({{*read_id(field(node, "source_id"))},
                                      tag(node, "path"),
                                      argument(type),
                                      digest,
                                      node.ordinal()});
        } else {
            auto& r = select(type, node);
            for (auto& desc : std::span{fields}.subspan(r.first, r.count)) {
                if (desc.has_files) {
                    if (auto child = node.find(desc.name))
                        files(*child, desc.type);
                }
            }
        }
    }
    void resolve() {
        std::sort(ids_.begin(), ids_.end(), [&](const Id& a, const Id& b) {
            step();
            return std::pair{a.key(), a.value.ordinal()} < std::pair{b.key(), b.value.ordinal()};
        });
        for (Size i = 1; i < ids_.size(); ++i) {
            auto& a = ids_[i - 1];
            auto& b = ids_[i];
            if (a.key() != b.key())
                continue;
            issue_ = CatalogIssue{b.value.ordinal(), "Id"};
            check(b.family == "Source");
            for (auto k : {"path", "sha256", "role"})
                check(tag(a.parent, k) == tag(b.parent, k));
        }
        for (auto& ref : refs_) {
            issue_ = CatalogIssue{ref.value.ordinal(), "Ref"};
            step();
            auto it = std::lower_bound(ids_.begin(), ids_.end(), ref.key(),
                                       [](const Id& a, const auto& key) { return a.key() < key; });
            check(it != ids_.end() && it->key() == ref.key() && (!ref.rigid || it->rigid));
        }
    }
    void array(NodeView node, Text type, Context ctx, NodeView owner) {
        check(is<ArrayTag>(node));
        auto inner = argument(type);
        auto matrix = type.starts_with("Mat<");
        auto cols = matrix ? extent(pop(inner), ctx) : 0;
        if (matrix || type.starts_with("Vec<"))
            check(node.size() == extent(pop(inner), ctx));
        Size i = 0;
        for (auto it = node.first(); it; it = it->next(), ++i) {
            auto prefix = push(i);
            if (matrix) {
                step();
                admit(depth_ < limits_.depth);
                ++depth_;
                check(is<ArrayTag>(*it) && it->size() == cols);
                ctx.row = i;
                Size j = 0;
                for (auto cell = it->first(); cell; cell = cell->next(), ++j) {
                    auto offset = push(j);
                    visit(*cell, inner, element(ctx, j), owner);
                    used_ = offset;
                }
                --depth_;
            } else {
                visit(*it, inner, inner == "ErrorGroup" ? ctx : element(ctx, i), owner);
                if (ctx.layout)
                    ctx.layout = ctx.layout->next();
            }
            used_ = prefix;
        }
    }
    void object(NodeView node, Text family, Context ctx) {
        auto& r = select(family, node);
        check(node.size() <= r.count);
        auto descriptors = std::span{fields}.subspan(r.first, r.count);
        for (auto& desc : descriptors)
            check(desc.optional || node.find(desc.name).has_value());
        shape(r, node);
        for (auto child = node.first(); child; child = child->next()) {
            auto key = *child->key();
            issue_ = CatalogIssue{child->ordinal(), family};
            auto desc = std::find_if(descriptors.begin(), descriptors.end(),
                                     [&](auto& item) { return item.name == key; });
            check(desc != descriptors.end());
            auto next = member(r, node, key, ctx);
            if (family == "Restart" && key == "budget") {
                auto observations = field(*result_.source_.root(), "observations");
                next = {{},
                        tag(node, "compatibility") == "same_environment_bitwise"
                            ? 0
                            : observations.size(),
                        Components::Restart,
                        0,
                        observations.first()};
            }
            if ((family == "ObservationBudget" || family == "ErrorGroup") &&
                (key == "absolute" || key == "relative" || key == "scale") && next.extent)
                check(child->size() == next.extent);
            if ((family == "Scale" && key == "values") || (family == "Restart" && key == "budget"))
                check(child->size() == next.extent);
            if (family == "ComparisonReference" && key == "uncertainty") {
                check(child->size() <= next.extent);
                if (next.components == Components::Reaction)
                    next.layout = field(node, "columns").first();
            }
            if (desc->type == "Text" && key != "description")
                check(!text(*child).empty() && text(*child).find(char{}) == Text::npos);
            // Dictionary keys are closed ASCII names without JSON Pointer escapes.
            auto prefix = push(key);
            visit(*child, desc->type, next, node);
            used_ = prefix;
        }
    }
    void visit(NodeView node, Text type, Context ctx, NodeView owner) {
        issue_ = CatalogIssue{node.ordinal(), type};
        step();
        admit(depth_ < limits_.depth);
        ++depth_;
        if (type.starts_with("List<") || type.starts_with("Vec<") || type.starts_with("Mat<"))
            array(node, type, ctx, owner);
        else if (type.starts_with("Tag{"))
            check(contains(type.substr(4, type.size() - 5), text(node)));
        else if (type == "Bool")
            check(is<bool>(node));
        else if (type == "Text") {
            auto value = text(node);
            if (!node.key())
                check(!value.empty() && value.find(char{}) == Text::npos);
        } else if (type == "FileRole")
            check(text(node) == ctx.role);
        else if (type == "Digest")
            check(text(node).size() == 64 &&
                  text(node).find_first_not_of("0123456789abcdef") == Text::npos);
        else if (type == "Index")
            check(read_index(node).has_value());
        else if (type == "signed-native-integer")
            static_cast<void>(integer(node));
        else if (type == "Count" || type == "PositiveCount") {
            auto value = node.value();
            auto p = std::get_if<std::uint64_t>(&value);
            if (p)
                check(type == "Count" || *p > 0);
            else
                check(integer(node) >= (type == "Count" ? 0 : 1));
        } else if (type == "TargetRef") {
            auto k = tag(owner);
            link(node, owner,
                 k == "shell"  ? "Shell"
                 : k == "beam" ? "Beam"
                               : "Mass",
                 false, k == "rigid");
        } else if (type.starts_with("Id<") || type.starts_with("Ref<")) {
            auto space = argument(type);
            auto define = type.starts_with("Id<");
            link(node, owner, space, define,
                 space == "Mass" && (define ? tag(owner) == "rigid" : node.key() == "rigid"));
        } else if (type == "Rational" || type == "Number" || type == "ExactQuantity")
            quantity(node, ctx.d,
                     type == "Rational" || (type == "ExactQuantity" && is<ObjectTag>(node)));
        else if (type.starts_with("Q<"))
            quantity(node, dimension(argument(type), ctx.d), false);
        else if (type.starts_with("Target{")) {
            check(tag(node) == type.substr(12, type.size() - 13));
            object(node, "Target", {});
        } else if (type.contains('<')) {
            auto args = argument(type);
            auto name = type.substr(0, type.find('<'));
            if (name == "ReferenceField") {
                ctx.extent = extent(pop(args), ctx);
                ctx.d = dimension(args);
            } else if (name == "FileRef")
                ctx.role = args;
            else if (name == "TimeSeries" || name == "Expression")
                ctx.extent = extent(args, ctx);
            else
                check(name == "PolyTerm" && args == "d,3");
            object(node, name, ctx);
        } else
            object(node, type, ctx);
        --depth_;
    }

public:
    Scan(InputDocument source, CatalogLimits limits, DocumentBudget& budget, std::stop_token cancel,
         std::optional<CatalogIssue>& issue)
        : limits_(limits),
          budget_(budget),
          cancel_(cancel),
          issue_(issue),
          result_(std::move(source)) {}
    FieldCatalog run() {
        auto root = *result_.source_.root();
        capacity_ = std::min<Size>(result_.source_.snapshot().size(), limits_.pointer_bytes);
        path_ = buffer(capacity_);
        visit(root, "Case", {}, root);
        reserve(ids_, definitions_);
        reserve(refs_, references_);
        reserve(result_.targets_, count_);
        result_.paths_ = buffer(total_);
        writing_ = true;
        total_ = 0;
        visit(root, "Case", {}, root);
        resolve();
        auto n = std::count_if(ids_.begin(), ids_.end(),
                               [](const Id& id) { return id.family == "Source"; });
        reserve(result_.files_, static_cast<Size>(n));
        files(root, "Case");
        check(result_.files_.size() == static_cast<Size>(n));
        issue_.reset();
        return std::move(result_);
    }
};
} // namespace uvlas::io::schema_detail
namespace uvlas::io {
numeric::Result<FieldCatalog> catalog_fields(const InputDocument& source, CatalogLimits limits,
                                             DocumentBudget& budget, std::stop_token cancel,
                                             std::optional<CatalogIssue>& issue) noexcept try {
    issue.reset();
    if (cancel.stop_requested())
        throw numeric::Code::Cancelled;
    if (!source.identity() || source.identity()->envelope != Envelope::Case)
        throw numeric::Code::InvalidInput;
    auto copy = source.clone(budget);
    if (!copy)
        return std::unexpected(copy.error());
    return schema_detail::Scan(std::move(*copy), limits, budget, cancel, issue).run();
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "case.fields"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "case.fields"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "case.fields"});
}
} // namespace uvlas::io
