#include "io/external_detail.hpp"
#include "io/nastran_detail.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io::deck_detail {
using enum Type;
using external_detail::identifier;
using schema_detail::field;
using schema_detail::integer;
using schema_detail::tag;

void Reader::expand(const BulkCard& card) {
    auto fields = card.data;
    while (fields.back().text.empty())
        fields = fields.first(fields.size() - 1);
    auto get = [&](Size n) {
        locate(fields[n]);
        return fields[n].text;
    };
    auto append = [&](U id, unsigned components) {
        grow(restraints_, cap_.expansions);
        restraints_.push_back({card.id, id, components});
    };
    if (card.type == Spc) {
        valid(fields.size() >= 3 && fields.size() <= 7 && fields.size() != 5);
        for (Size n = 1; n < fields.size(); n += 3) {
            auto id = number(get(n));
            lookup({Space::Grid, id});
            append(id, mask(get(n + 1)));
        }
        return;
    }
    valid(fields.size() >= 3);
    auto components = mask(get(1));
    if (fields.size() >= 4 && get(3) == "THRU") {
        valid(fields.size() == 5);
        auto lo = number(get(2)), hi = number(get(4));
        valid(lo > 0 && lo < hi);
        // Never expand the numerical gap between sparse GRID identifiers.
        auto before = restraints_.size();
        for (auto& index : ids_) {
            step();
            if (index.key.space == Space::Grid && index.key.id >= lo && index.key.id <= hi)
                append(index.key.id, components);
        }
        valid(restraints_.size() > before);
    } else {
        for (Size n = 2; n < fields.size(); ++n) {
            if (get(n).empty())
                continue;
            auto id = number(get(n));
            lookup({Space::Grid, id});
            append(id, components);
        }
    }
}
void Reader::bind(NodeView root, NodeView table) {
    auto model = field(root, "model");
    auto target = [&](Text space, U id) {
        for (auto it = field(model, space).first(); it; it = it->next()) {
            step();
            if (identifier(*it, "id") == id)
                return *it;
        }
        throw Code::InvalidInput;
    };
    auto geometry = target("geometry", identifier(table, "geometry"));
    valid(tag(geometry) == "nastran" &&
          external_detail::source_id(field(geometry, "deck")) == out_.origin_.source.value &&
          external_detail::source_id(field(geometry, "sidecar")) ==
              out_.origin_.sidecar.source.value);
    supported(field(geometry, "excluded_cards").size() == 0);
    auto& cards = out_.cards_;
    auto& bound = out_.bound_;
    auto add = [&](NodeView row, Space space, Text key) {
        issue_.node = row.ordinal();
        auto i = lookup({space, identifier(row, space == Space::Material ? "mid" : "element")});
        auto& card = cards[i];
        locate(card.name);
        grow(bound, cap_.expansions);
        bound.push_back({i, identifier(row, key), row.ordinal()});
        return i;
    };
    for (auto row = field(table, "materials").first(); row; row = row->next()) {
        auto index = add(*row, Space::Material, "material");
        auto kind = tag(target("materials", bound.back().target));
        valid(kind == (cards[index].type == Mat1 ? "isotropic" : "orthotropic3d"));
    }
    auto mapped = [&](U mid) {
        auto i = lookup({Space::Material, mid});
        for (auto& entry : bound) {
            step();
            if (entry.card == i)
                return entry.target;
        }
        throw Code::InvalidInput;
    };
    for (auto row = field(table, "shells").first(); row; row = row->next()) {
        auto& face = cards[add(*row, Space::Element, "shell")];
        valid(face.type == Ctria3 || face.type == Cquad4);
        auto chart = field(*row, "chart");
        valid(field(chart, "vertices").size() == (face.type == Ctria3 ? 3U : 4U));
        auto shell = target("shells", bound.back().target);
        auto layers = field(shell, "layers");
        auto pid = face.data[1].text.empty() ? face.id : number(face.data[1].text);
        auto& prop = cards[lookup({Space::Property, pid})];
        locate(prop.name);
        if (prop.type == Pshell) {
            for (Size n : {1U, 3U, 5U, 10U}) {
                if (n >= prop.data.size() || prop.data[n].text.empty())
                    continue;
                locate(prop.data[n]);
                auto material = mapped(number(prop.data[n].text));
                for (auto layer = layers.first(); layer; layer = layer->next()) {
                    step();
                    valid(identifier(*layer, "material") == material);
                }
            }
        } else {
            numeric::Array<U> plies;
            Size last = prop.data.size();
            while (prop.data[last - 1].text.empty())
                --last;
            for (Size n = 8; n < last; n += 4) {
                step();
                grow(plies, cap_.expansions);
                locate(prop.data[n]);
                auto mid = prop.data[n].text;
                auto id = mid.empty() ? plies.back() : mapped(number(mid));
                plies.push_back(id);
            }
            bool sym = prop.data[7].text == "SYM";
            valid(layers.size() == plies.size() * (sym ? 2U : 1U));
            Size p = 0;
            for (auto layer = layers.first(); layer; layer = layer->next()) {
                step();
                auto index = tag(chart, "orientation") == "reversed" ? layers.size() - 1 - p : p;
                if (index >= plies.size())
                    index = layers.size() - 1 - index;
                valid(identifier(*layer, "material") == plies[index]);
                ++p;
            }
        }
    }
    auto group = [&](Text name, Text key, Type type) {
        for (auto row = field(table, name).first(); row; row = row->next())
            valid(cards[add(*row, Space::Element, key)].type == type);
    };
    group("beams", "beam", Cbeam);
    group("masses", "mass", Conm2);
    group("joints", "joint", Rbe2);
    Size total = 0;
    for (auto& c : cards)
        if (domain(c.type) == Space::Element)
            ++total;
    valid(total > 0 && total == bound.size() - field(table, "materials").size());

    // A sidecar selects sets, never an inferred union of all deck constraints.
    // A combination overrides a direct set with the same SID.
    auto& chosen = out_.supports_;
    auto supports = field(table, "supports");
    admit(supports.size() <= cap_.expansions);
    room(chosen, supports.size());
    for (auto row = supports.first(); row; row = row->next()) {
        issue_.node = row->ordinal();
        auto sid = identifier(*row, "set"), grid = identifier(*row, "grid");
        unsigned requested = 0;
        for (auto c = field(*row, "components").first(); c; c = c->next())
            requested |= 1U << (integer(*c) - 1);
        auto first = std::find_if(chosen.begin(), chosen.end(), [&](auto& v) {
                         step();
                         return v.set == sid;
                     }) == chosen.end();
        unsigned actual = 0;
        auto include = [&](U member) {
            for (auto& restraint : restraints_) {
                step();
                if (restraint.set != member)
                    continue;
                if (restraint.grid == grid)
                    actual |= restraint.mask;
                if (!first)
                    continue;
                bool covered = false;
                for (auto r = supports.first(); r; r = r->next()) {
                    step();
                    if (identifier(*r, "set") == sid && identifier(*r, "grid") == restraint.grid) {
                        covered = true;
                        break;
                    }
                }
                valid(covered);
            }
        };
        auto it = std::find_if(cards.begin(), cards.end(), [&](auto& c) {
            step();
            return c.type == Spcadd && c.id == sid;
        });
        if (it == cards.end())
            include(sid);
        else {
            locate(it->name);
            for (auto v : it->data.subspan(1))
                if (!v.text.empty())
                    include(number(v.text));
        }
        valid(requested == actual);
        chosen.push_back({sid, grid, identifier(*row, "support"), actual, row->ordinal()});
    }
}
} // namespace uvlas::io::deck_detail
