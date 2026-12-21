#include "io/external_detail.hpp"

#include <boost/hash2/sha2.hpp>

#include <algorithm>
#include <charconv>
#include <limits>

namespace uvlas::io::schema_detail {
class ExternalAccess {
public:
    static NodeView root(const FieldCatalog& parent) {
        auto value = parent.source_.root();
        if (!value)
            throw Code::StaleGeneration;
        return *value;
    }
};
} // namespace uvlas::io::schema_detail
namespace uvlas::io::external_detail {
namespace {
// Observation conditions bind the physical projection, independent of object
// order or equivalent decimal spelling. Never hash a binary64 approximation.
class Condition {
    Check& test_;
    boost::hash2::sha2_256 hash_;
    void emit(Text bytes) {
        test_.step(bytes.size());
        if (!bytes.empty())
            hash_.update(bytes.data(), bytes.size());
    }
    void head(Text kind, Size n) {
        char digits[32];
        auto [end, ec] = std::to_chars(digits, digits + sizeof(digits), n);
        check(ec == std::errc{});
        emit(kind);
        emit(Text{digits, end});
        emit(":");
    }
    void string(Text s) {
        head("s", s.size());
        emit(s);
    }
    void decimal(Text raw) {
        test_.charge(raw.size() + 40, 1);
        auto exponent = std::int64_t{};
        auto split = raw.find_first_of("eE");
        if (split != Text::npos) {
            auto e = raw.substr(split + 1);
            if (e.starts_with('+'))
                e.remove_prefix(1);
            auto result = std::from_chars(e.data(), e.data() + e.size(), exponent);
            admit(result.ec == std::errc{} && result.ptr == e.data() + e.size());
            raw = raw.substr(0, split);
        }
        bool negative = raw.starts_with('-');
        if (negative)
            raw.remove_prefix(1);
        auto dot = raw.find('.');
        std::string digits(raw);
        if (dot != Text::npos) {
            digits.erase(dot, 1);
            auto n = static_cast<std::int64_t>(digits.size() - dot);
            admit(exponent >= INT64_MIN + n);
            exponent -= n;
        }
        auto first = digits.find_first_not_of('0');
        if (first == Text::npos) {
            emit("d1:0");
            return;
        }
        digits.erase(0, first);
        while (digits.back() == '0') {
            admit(exponent < INT64_MAX);
            digits.pop_back();
            ++exponent;
        }
        if (negative)
            digits.insert(0, 1, '-');
        digits += 'e';
        digits += std::to_string(exponent);
        head("d", digits.size());
        emit(digits);
    }
    void encode(NodeView v, bool root = false) {
        test_.step();
        auto value = v.value();
        if (is<ObjectTag>(v)) {
            test_.charge(v.size(), sizeof(NodeView));
            std::vector<NodeView> order;
            order.reserve(v.size());
            for (auto item = v.first(); item; item = item->next()) {
                auto key = *item->key();
                if (!root || key == "schema" || key == "units" || key == "model" || key == "flow" ||
                    key == "analysis" || key == "numerics" || key == "initial" || key == "restart")
                    order.push_back(*item);
            }
            std::sort(order.begin(), order.end(), [&](NodeView a, NodeView b) {
                test_.step();
                return *a.key() < *b.key();
            });
            head("o", order.size());
            for (auto item : order) {
                string(*item.key());
                encode(item);
            }
        } else if (is<ArrayTag>(v)) {
            head("a", v.size());
            for (auto item = v.first(); item; item = item->next())
                encode(*item);
        } else if (auto s = std::get_if<Text>(&value))
            string(*s);
        else if (auto flag = std::get_if<bool>(&value))
            emit(*flag ? "t" : "f");
        else if (auto i = std::get_if<std::int64_t>(&value))
            decimal(std::to_string(*i));
        else if (auto u = std::get_if<U>(&value))
            decimal(std::to_string(*u));
        else if (auto d = std::get_if<DecimalToken>(&value))
            decimal(d->spelling);
        else
            emit("n");
    }

public:
    explicit Condition(Check& test) : test_(test) {}
    void match(Text digest) {
        emit("uvlas.observation-condition/1\n");
        encode(test_.root, true);
        auto bytes = hash_.result();
        check(digest.size() == 64);
        constexpr Text hex = "0123456789abcdef";
        Size i = 0;
        for (auto b : bytes) {
            check(hex[b >> 4] == digest[i] && hex[b & 15U] == digest[i + 1]);
            i += 2;
        }
    }
};
void triple(Check& test, NodeView a, NodeView b, Units units = {}, Dimension dim = {}) {
    check(is<ArrayTag>(a) && is<ArrayTag>(b) && a.size() == 3 && b.size() == 3);
    for (Size i = 0; i < 3; ++i)
        check(test.number(at(a, i), units, dim) == test.number(at(b, i)));
}
void descriptor(Check& test, NodeView owner, NodeView observed, bool point, Units units) {
    supported(tag(field(owner, "basis")) == "world");
    auto basis = field(observed, "basis");
    test.record(basis, {"kind"});
    check(tag(basis) == "world");
    if (point) {
        test.record(observed, {"kind", "quantity", "basis", "point"});
        check(tag(observed) == "point" && tag(observed, "quantity") == "displacement");
        auto a = field(owner, "point"), b = field(observed, "point");
        test.record(b, {"target", "coordinates", "side"});
        auto tb = field(b, "target");
        test.record(tb, {"kind", "id"});
        check(tag(tb) == "shell" && identifier(field(a, "target"), "id") == identifier(tb, "id"));
        check(tag(a, "side") == tag(b, "side"));
        triple(test, field(a, "coordinates"), field(b, "coordinates"));
    } else {
        test.record(observed, {"kind", "basis", "support", "origin_m"});
        check(tag(observed) == "reaction" &&
              identifier(owner, "support") == identifier(observed, "support"));
        triple(test, field(owner, "origin"), field(observed, "origin_m"), units, dimension("L"));
    }
}
void match_components(Check& test, NodeView list, NodeView ref, bool point, U id, Units units,
                      std::vector<ReferenceComponent>& out) {
    auto columns = array(ref, "columns", 1), bounds = array(ref, "uncertainty", 1);
    check(columns.size() == list.size() && list.size() <= (point ? 3U : 6U));
    constexpr Text names[] = {"x", "y", "z", "Fx", "Fy", "Fz", "Mx", "My", "Mz"};
    Size count = 0;
    for (auto name : std::span{names}.subspan(point ? 0U : 3U, point ? 3U : 6U)) {
        auto unit = point ? "m" : name.front() == 'F' ? "N" : "N*m";
        auto d = dimension(point ? "L" : name.front() == 'F' ? "force" : "energy");
        std::optional<Size> slot;
        for (Size j = 0; j < columns.size(); ++j)
            if (text(at(columns, j)) == name) {
                check(!slot);
                slot = j;
            }
        if (!slot)
            continue;
        bool matched = false;
        for (auto item = list.first(); item; item = item->next()) {
            test.record(*item, {"name", "unit", "value", "uncertainty"});
            if (tag(*item, "name") != name)
                continue;
            check(!matched && tag(*item, "unit") == unit);
            auto uncertainty = test.number(field(*item, "uncertainty"));
            check(uncertainty >= 0 && uncertainty == test.number(at(bounds, *slot), units, d));
            auto value = test.number(field(*item, "value"));
            out.push_back({id, name, unit, std::move(value), std::move(uncertainty)});
            matched = true;
        }
        check(matched);
        ++count;
    }
    check(count == list.size());
}
void observations(Check& test, NodeView doc, std::vector<ReferenceComponent>& out) {
    auto owner = test.root;
    supported(tag(field(owner, "analysis")) == "static");
    auto units = read_detail::read_units(owner);
    auto records = array(doc, "observations", 1);
    auto cases = array(owner, "observations");
    check(records.size() <= cases.size());
    Condition(test).match(tag(doc, "condition_sha256"));
    admit(records.size() <= out.max_size() / 6);
    test.charge(records.size(), 6 * sizeof(ReferenceComponent));
    out.reserve(records.size() * 6);
    Size count = 0;
    for (auto v = cases.first(); v; v = v->next()) {
        test.step();
        auto comparison = field(*v, "comparison");
        auto ref = field(comparison, "reference");
        if (tag(ref) != "file" || source_id(field(ref, "source")) != test.file.value)
            continue;
        test.issue.declaration = field(ref, "source").ordinal();
        ++count;
        auto id = identifier(*v, "id");
        auto row = test.find(records, id);
        test.record(row, {"id", "observation", "comparison", "components"});
        auto point = tag(*v) == "point";
        supported((point && tag(*v, "quantity") == "displacement" &&
                   tag(field(field(*v, "point"), "target")) == "shell") ||
                  tag(*v) == "reaction");
        supported(tag(comparison, "statistic") == "instantaneous" &&
                  tag(comparison, "side") == "right");
        descriptor(test, *v, field(row, "observation"), point, units);
        auto time = field(row, "comparison");
        test.record(time, {"statistic", "time_s", "time_side"});
        check(tag(time, "statistic") == "instantaneous" && tag(time, "time_side") == "right");
        auto seconds = test.number(field(time, "time_s"));
        for (auto bound = field(comparison, "window").first(); bound; bound = bound->next())
            check(seconds == test.number(*bound, units, dimension("T")));
        match_components(test, array(row, "components", 1), ref, point, id, units, out);
    }
    check(records.size() == count);
}
} // namespace
} // namespace uvlas::io::external_detail
namespace uvlas::io {
using namespace external_detail;
numeric::Result<CheckedJson>
check_external_json(const FieldCatalog& parent, const RootSnapshots& files, SourceId id,
                    ExternalLimits limits, DocumentBudget& budget, std::stop_token stop,
                    std::optional<ExternalIssue>& diagnostic) noexcept try {
    auto& issue = diagnostic.emplace();
    issue.file = id;
    Check test{ExternalAccess::root(parent), id, limits, budget, stop, issue};
    test.step();
    auto identity = parent.identity();
    auto declared = parent.files();
    auto ref = std::find_if(declared.begin(), declared.end(), [&](auto& item) {
        test.step();
        return item.id.value == id.value;
    });
    check(ref != declared.end());
    issue.declaration = ref->node;
    auto slice = files.lookup(parent, id, ref->role);
    if (!slice)
        throw slice.error().code;
    bool obs = ref->role == "observation-reference";
    bool gmsh = ref->role == "gmsh-sidecar";
    supported(obs || gmsh || ref->role == "nastran-sidecar");
    auto kind = obs    ? Envelope::ObservationReference
                : gmsh ? Envelope::GmshSidecar
                       : Envelope::NastranSidecar;
    auto parsed = read_document(*slice, id, kind, limits.input, budget, issue.syntax);
    if (!parsed)
        throw parsed.error().code;
    check(parsed->identity()->digest == ref->digest);
    CheckedJson result(std::move(*parsed), *identity);
    test.external = &result.document_;
    auto root = *result.document_.root();
    issue.node = root.ordinal();
    if (obs)
        observations(test, root, result.components_);
    else
        sidecar(test, root, gmsh);
    test.step();
    diagnostic.reset();
    return result;
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "PrepareModel"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "PrepareModel"});
} catch (...) {
    return std::unexpected(numeric::Failure{Code::InvalidInput, "PrepareModel"});
}
} // namespace uvlas::io
