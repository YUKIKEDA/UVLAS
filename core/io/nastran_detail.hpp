#pragma once
#include "io/mesh_detail.hpp"
#include "io/nastran.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io::deck_detail {
using namespace mesh_detail;
using Type = BulkType;
enum class Space { Grid, Coord, Material, Property, Element, Direct, Combination };
struct Key {
    Space space;
    U id;
    auto operator<=>(const Key&) const = default;
};
struct Index {
    Key key;
    Size row;
};
struct Restraint {
    U set, grid;
    unsigned mask;
};
class Reader : public Plan {
    DeckSelection out_;
    DeckIssue& issue_;
    DeckLimit cap_;
    numeric::Array<Index> ids_;
    numeric::Array<Restraint> restraints_;
    template <class T>
    void room(numeric::Array<T>& list, U count) {
        reserve(list, count);
        list.reserve(count);
    }
    template <class T>
    void grow(numeric::Array<T>& list, U limit) {
        admit(list.size() < limit);
        if (list.size() == list.capacity()) {
            admit(list.size() <= list.max_size() / 2);
            room(list, std::min<U>(limit, std::max<U>(1, list.size() * 2)));
        }
    }
    void locate(BulkField field) {
        issue_.line = field.line;
        issue_.column = field.column;
    }
    void parse();
    void verify();
    void bind(NodeView root, NodeView table);
    Size lookup(Key key);
    void validate(const BulkCard& card);
    void expand(const BulkCard& card);

public:
    Reader(DeckOrigin origin, DeckLimit cap, DocumentBudget& budget, std::stop_token stop,
           DeckIssue& issue)
        : Plan(budget, cap.work, stop), out_(origin), issue_(issue), cap_(cap) {}
    DeckSelection run(std::span<const std::byte> bytes, NodeView root, NodeView table);
};
// Exactly compare bounded station fractions without passing through a double.
struct Decimal {
    int sign{};
    std::array<char, 80> digits{};
    int exponent{};
    bool operator==(const Decimal&) const = default;
};
Decimal decimal(Text);
Space domain(Type);
U number(Text value);
unsigned mask(Text value);
} // namespace uvlas::io::deck_detail
