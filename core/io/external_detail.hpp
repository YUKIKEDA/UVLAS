#pragma once
#include "io/external_json.hpp"
#include "io/schema_detail.hpp"
#include "io/si_read.hpp"

#include <initializer_list>

namespace uvlas::io::schema_detail {
class ExternalAccess {
public:
    static const InputDocument& document(const FieldCatalog& parent) noexcept {
        return parent.source_;
    }
    static NodeView root(const FieldCatalog& parent) {
        auto value = parent.source_.root();
        if (!value)
            throw Code::StaleGeneration;
        return *value;
    }
};
} // namespace uvlas::io::schema_detail
namespace uvlas::io::external_detail {
using namespace schema_detail;
using U = std::uint64_t;
inline void supported(bool yes) {
    if (!yes)
        throw Code::Unsupported;
}
inline U identifier(NodeView node, Text key) {
    auto result = read_id(field(node, key));
    check(result.has_value());
    return *result;
}
inline U source_id(NodeView ref) {
    return identifier(ref, "source_id");
}
inline NodeView array(NodeView parent, Text name, Size minimum = 0) {
    auto v = field(parent, name);
    check(is<ArrayTag>(v) && v.size() >= minimum);
    return v;
}
inline NodeView at(NodeView list, Size index) {
    check(is<ArrayTag>(list) && index < list.size());
    auto v = list.first();
    for (Size i = 0; i < index; ++i)
        v = v->next();
    return *v;
}
struct Check {
    NodeView root;
    SourceId file;
    ExternalLimits limits;
    DocumentBudget& budget;
    std::stop_token stop;
    ExternalIssue& issue;
    const InputDocument* external{};
    void step(U cost = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(cost <= limits.work);
        limits.work -= cost;
    }
    void charge(U count, U size) {
        admit(budget.charged <= budget.capacity &&
              count <= (budget.capacity - budget.charged) / size);
        budget.charged += count * size;
    }
    void record(NodeView v, std::initializer_list<Text> keys,
                std::initializer_list<Text> optional = {}) {
        step();
        if (external && external->owns(v))
            issue.node = v.ordinal();
        check(is<ObjectTag>(v) && v.size() >= keys.size() &&
              v.size() <= keys.size() + optional.size());
        Size count = 0;
        for (auto k : keys)
            check(v.find(k).has_value());
        for (auto k : optional)
            if (v.find(k))
                ++count;
        check(v.size() == keys.size() + count);
    }
    Rational number(NodeView v, Units units = {}, Dimension d = {}, bool rational = false) {
        step();
        if (external && external->owns(v))
            issue.node = v.ordinal();
        check(is<ObjectTag>(v) == rational);
        auto literal = v.value();
        if (auto token = std::get_if<DecimalToken>(&literal)) {
            charge(token->spelling.size() + 1, 1);
            step(token->spelling.size());
        } else if (rational) {
            for (auto key : {"numerator", "denominator"}) {
                auto length = tag(v, key).size();
                charge(length + 1, 1);
                step(length);
            }
        } else
            charge(21, 1);
        // Reserve the allowed exact numerator/denominator work space before materialization.
        charge(limits.exact.bits / 8 + 1, 2);
        auto recipe = read_detail::read_value(v, units, d, limits.token);
        auto q = recipe.materialize(limits.exact);
        if (!q)
            throw q.error().code;
        return std::move(*q);
    }
    NodeView find(NodeView list, U id) {
        for (auto v = list.first(); v; v = v->next()) {
            step();
            if (identifier(*v, "id") == id)
                return *v;
        }
        throw Code::InvalidInput;
    }
};
void sidecar(Check&, NodeView, bool);
} // namespace uvlas::io::external_detail
