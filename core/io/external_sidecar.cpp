#include "io/external_detail.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io::external_detail {
namespace {
U positive(NodeView field_owner, Text key) {
    auto n = identifier(field_owner, key);
    check(n > 0);
    return n;
}
U physical(Check& test, NodeView v, bool surface = false) {
    test.record(v, {"dimension", "tag"});
    auto d = integer(field(v, "dimension")), tag_value = integer(field(v, "tag"));
    check(d >= 0 && d <= 2 && (!surface || d == 2) && tag_value > 0 && tag_value <= INT32_MAX);
    return (static_cast<U>(d) << 32) | static_cast<U>(tag_value);
}
void chart(Check& test, NodeView v) {
    test.record(v, {"vertices", "orientation"});
    auto orientation = tag(v, "orientation");
    check(orientation == "same" || orientation == "reversed");
    auto vertices = array(v, "vertices", 3);
    check(vertices.size() <= 4);
    for (auto point = vertices.first(); point; point = point->next()) {
        check(is<ArrayTag>(*point) && point->size() == 2);
        for (auto axis = point->first(); axis; axis = axis->next()) {
            test.record(*axis, {"numerator", "denominator"});
            static_cast<void>(test.number(*axis, {}, {}, true));
        }
    }
}
class Unique {
    numeric::Array<std::pair<U, U>> keys_;
    Check& test_;

public:
    explicit Unique(Check& test) : test_(test) {}
    void add(U a, U b = 0) {
        auto key = std::pair{a, b};
        for (auto old : keys_) {
            test_.step();
            check(old != key);
        }
        if (keys_.size() == keys_.capacity()) {
            admit(keys_.size() <= keys_.max_size() / 2);
            auto capacity = std::max<Size>(1, keys_.size() * 2);
            test_.charge(capacity, sizeof(key));
            keys_.reserve(capacity);
        }
        keys_.push_back(key);
    }
};
void map_layers(Check& test, NodeView side, NodeView shell, NodeView pg, Units units) {
    if (auto layers = side.find("material_layers")) {
        auto actual = array(shell, "layers", 1);
        check(is<ArrayTag>(*layers) && layers->size() == actual.size());
        auto expected = actual.first();
        for (auto it = layers->first(); it; it = it->next()) {
            test.record(*it, {"layer", "material"});
            check(identifier(*it, "layer") == identifier(*expected, "id") &&
                  identifier(*it, "material") == identifier(*expected, "material"));
            expected = expected->next();
        }
    }
    if (auto full = side.find("full_thickness")) {
        auto dim = dimension("L");
        auto declared = test.number(*full, units, dim);
        check(declared > 0);
        auto thickness = array(field(pg, "thickness"), "values", 1);
        auto root_units = read_detail::read_units(test.root);
        // Only a constant Case field can be compared without an imported footprint.
        auto first = test.number(*thickness.first(), root_units, dim);
        for (auto v = thickness.first()->next(); v; v = v->next())
            supported(test.number(*v, root_units, dim) == first);
        check(first == declared);
    }
}
void fields(Check& test, NodeView doc, bool gmsh, Units units) {
    auto model = field(test.root, "model");
    auto target = [&](NodeView row, Text key, Text space) {
        return test.find(array(model, space), identifier(row, key));
    };
    Unique elements(test);
    for (auto row = array(doc, "shells").first(); row; row = row->next()) {
        if (gmsh)
            test.record(*row, {"physical", "shell", "faces"},
                        {"material_layers", "full_thickness"});
        else
            test.record(*row, {"element", "shell", "chart"});
        auto shell = target(*row, "shell", "shells");
        auto pg = target(shell, "geometry", "geometry");
        check(tag(pg) == "pg");
        if (gmsh) {
            physical(test, field(*row, "physical"), true);
            for (auto face = array(*row, "faces", 1).first(); face; face = face->next()) {
                test.record(*face, {"element", "chart"});
                elements.add(positive(*face, "element"));
                chart(test, field(*face, "chart"));
            }
            map_layers(test, *row, shell, pg, units);
        } else {
            elements.add(positive(*row, "element"));
            chart(test, field(*row, "chart"));
        }
    }
    Unique supports(test);
    for (auto row = array(doc, "supports").first(); row; row = row->next()) {
        if (gmsh) {
            test.record(*row, {"physical", "support"});
            supports.add(physical(test, field(*row, "physical")), identifier(*row, "support"));
        } else {
            test.record(*row, {"set", "grid", "components", "support"});
            supports.add(positive(*row, "set"), positive(*row, "grid"));
            std::int64_t previous = 0;
            for (auto c = array(*row, "components", 1).first(); c; c = c->next()) {
                test.step();
                auto n = integer(*c);
                check(n > previous && n <= 6);
                previous = n;
            }
        }
        target(*row, "support", "supports");
    }
    if (gmsh) {
        Unique joints(test);
        for (auto row = array(doc, "joints").first(); row; row = row->next()) {
            test.record(*row, {"first", "second", "joint"});
            auto a = physical(test, field(*row, "first"));
            auto b = physical(test, field(*row, "second"));
            joints.add(a, b);
            target(*row, "joint", "joints");
        }
    } else {
        Unique materials(test);
        for (auto row = array(doc, "materials").first(); row; row = row->next()) {
            test.record(*row, {"mid", "material"});
            materials.add(positive(*row, "mid"));
            target(*row, "material", "materials");
        }
        auto group = [&](Text space, Text key) {
            for (auto row = array(doc, space).first(); row; row = row->next()) {
                test.record(*row, {"element", key});
                elements.add(positive(*row, "element"));
                target(*row, key, space);
            }
        };
        group("beams", "beam");
        group("masses", "mass");
        group("joints", "joint");
    }
}
} // namespace
void sidecar(Check& test, NodeView doc, bool gmsh) {
    auto geometries = array(field(test.root, "model"), "geometry");
    auto owner = identifier(doc, "geometry");
    Size matched = 0;
    for (auto g = geometries.first(); g; g = g->next()) {
        test.step();
        if (tag(*g) != (gmsh ? "gmsh" : "nastran"))
            continue;
        auto ref = field(*g, "sidecar");
        if (source_id(ref) != test.file.value)
            continue;
        test.issue.declaration = ref.ordinal();
        check(identifier(*g, "id") == owner);
        if (auto conversion = doc.find("conversion")) {
            // fit already carries the same conversion budget on the Case.
            check(!gmsh || tag(field(*g, "reference")) == "supplied");
            test.record(*conversion,
                        {"distance_budget", "normal_budget", "conversion_observations"});
            auto units = read_detail::read_units(test.root);
            check(test.number(field(*conversion, "distance_budget"), units, dimension("L")) > 0);
            check(test.number(field(*conversion, "normal_budget")) > 0);
            auto selected = array(*conversion, "conversion_observations", 1);
            auto observations = array(test.root, "observations");
            for (auto it = selected.first(); it; it = it->next()) {
                auto id = read_id(*it);
                check(id.has_value());
                test.find(observations, *id);
            }
        }
        ++matched;
    }
    check(matched == 1);
    Units units{};
    if (gmsh) {
        auto length = tag(doc, "length");
        constexpr Text names[] = {"m", "mm", "cm", "km", "in", "ft"};
        auto it = std::find(std::begin(names), std::end(names), length);
        check(it != std::end(names));
        units.length = static_cast<Length>(it - std::begin(names));
    } else {
        auto name = tag(doc, "generator");
        check(!name.empty() && name.find(char{}) == Text::npos);
        units = read_detail::read_units(doc);
    }
    fields(test, doc, gmsh, units);
}
} // namespace uvlas::io::external_detail
