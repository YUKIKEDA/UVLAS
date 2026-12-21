#include "io/schema_detail.hpp"

#include <utility>
namespace uvlas::io::schema_detail {
std::int64_t integer(NodeView node) {
    auto value = node.value();
    if (auto p = std::get_if<std::int64_t>(&value))
        return *p;
    if (auto p = std::get_if<std::uint64_t>(&value); p && std::in_range<std::int64_t>(*p))
        return static_cast<std::int64_t>(*p);
    throw Code::InvalidInput;
}

Dimension dimension(Text id, Dimension variable) {
    struct Entry {
        Text name;
        Dimension d;
    };
    static constexpr Entry entries[] = {{"1", {}},
                                        {"1/T", {0, 0, -1, 0}},
                                        {"1/T2", {0, 0, -2, 0}},
                                        {"L", {1, 0, 0, 0}},
                                        {"L/T", {1, 0, -1, 0}},
                                        {"L/T2", {1, 0, -2, 0}},
                                        {"L2", {2, 0, 0, 0}},
                                        {"L2/T", {2, 0, -1, 0}},
                                        {"L4", {4, 0, 0, 0}},
                                        {"M", {0, 1, 0, 0}},
                                        {"M*L", {1, 1, 0, 0}},
                                        {"M*L2", {2, 1, 0, 0}},
                                        {"M/L", {-1, 1, 0, 0}},
                                        {"M/L3", {-3, 1, 0, 0}},
                                        {"T", {0, 0, 1, 0}},
                                        {"angle", {0, 0, 0, 1}},
                                        {"angle/L", {-1, 0, 0, 1}},
                                        {"angle/T", {0, 0, -1, 1}},
                                        {"energy", {2, 1, -2, 0}},
                                        {"energy/L", {1, 1, -2, 0}},
                                        {"force", {1, 1, -2, 0}},
                                        {"force*L", {2, 1, -2, 0}},
                                        {"pressure", {-1, 1, -2, 0}},
                                        {"pressure*T", {-1, 1, -1, 0}},
                                        {"force/L3", {-2, 1, -2, 0}}};
    if (id == "d")
        return variable;
    for (auto& entry : entries)
        if (id == entry.name)
            return entry.d;
    throw Code::InvalidInput;
}
namespace {
Dimension exponents(NodeView list) {
    Dimension d{};
    check(is<ArrayTag>(list) && list.size() == 4);
    auto it = list.first();
    for (auto& e : d) {
        const auto n = integer(*it);
        check(std::in_range<std::int16_t>(n));
        e = static_cast<std::int16_t>(n);
        it = it->next();
    }
    return d;
}
Context scale(NodeView node) {
    if (tag(node) == "explicit_layout") {
        auto layout = field(node, "dimensions");
        check(is<ArrayTag>(layout));
        return {{}, layout.size(), Components::Explicit, 0, layout.first()};
    }
    auto f = tag(node, "field");
    if (f == "shell_position" || f == "beam_translation" || f == "rigid_translation" ||
        f == "wake_position")
        return {dimension("L"), 3};
    if (f == "beam_rotation" || f == "rigid_rotation")
        return {dimension("angle"), 3};
    if (f == "structural_velocity" || f == "transport_residual")
        return {dimension("L/T"), 3};
    if (f == "structural_angular_velocity")
        return {dimension("angle/T"), 3};
    if (f == "circulation" || f == "wake_strength")
        return {dimension("L2/T"), 1};
    if (f == "aero_residual")
        return {dimension("L/T"), 1};
    if (f == "force_balance")
        return {dimension("force"), 3};
    if (f == "moment_balance")
        return {dimension("energy"), 3};
    throw Code::InvalidInput;
}
} // namespace
Context observation(NodeView node) {
    auto k = tag(node);
    if (k == "reaction")
        return {dimension("force"), 6, Components::Reaction};
    if (k == "stress") {
        auto m = tag(node, "measure");
        return {dimension(m == "green" ? "1" : "pressure"), m == "first_pk" ? 9U : 6U};
    }
    auto q = tag(node, "quantity");
    if (k == "mode")
        return {dimension(q == "subspace" ? "angle" : "1/T"), 1};
    if (q == "velocity")
        return {dimension("L/T"), 3};
    if (q == "acceleration")
        return {dimension("L/T2"), 3};
    if (q == "force")
        return {dimension("force"), 3};
    if (q == "moment")
        return {dimension("energy"), 3};
    if (q == "coefficient")
        return {{}, 3};
    check(q == "position" || q == "displacement");
    return {dimension("L"), 3};
}

Context member(const Record& record, NodeView node, Text name, Context context) {
    auto f = record.family;
    if (f == "Observation" && (name == "budget" || name == "comparison"))
        return observation(node);
    if (f == "ObservationBudget" || f == "ErrorGroup" || f == "Comparison" ||
        f == "ComparisonReference")
        return name == "relative" ? Context{{}, context.extent} : context;
    if (f == "Scale" && name == "values")
        return scale(node);
    if (f == "ConstraintScalePolicy")
        return {dimension(name == "orientation" ? "angle" : "L")};
    if (f == "ComponentScale3" || f == "Planes" || f == "TimeSeries" || f == "PointCheck" ||
        f == "FullShellField" || f == "CellField" || f == "VectorPolynomial" || f == "VectorTerm" ||
        f == "PolyTerm")
        return context;
    if (f == "ReferenceField" || f == "ExpressionDomain") {
        if (name == "origin" || name == "lengths" || name == "lower" || name == "upper")
            return {dimension(tag(node, "coordinates") == "chart" ? "1" : "L")};
        return context;
    }
    if (f == "Expression" || f == "FileRef")
        return context;
    if (f == "ExprNode" && name == "value")
        return {exponents(field(node, "dimensions"))};
    if ((f == "MaterialPoint" || f == "InitialPoint") && name == "coordinates") {
        auto k = tag(field(node, "target"));
        if (k == "beam")
            return {{}, 3, Components::BeamLocal};
        if (k == "rigid")
            return {dimension("L")};
    }
    if (f == "Beam" && name == "initial_strain")
        return {{}, 6, Components::Strain};
    if ((f == "Beam" && name == "viscosity") || (f == "Section" && name == "stiffness"))
        return {{1, 1, static_cast<std::int16_t>(name == "viscosity" ? -1 : -2), 0},
                6,
                Components::BeamMatrix};
    if (f == "Support" && (name == "damping" || name == "stiffness"))
        return {{2, 1, static_cast<std::int16_t>(name == "damping" ? -1 : -2), 0},
                6,
                Components::SupportMatrix};
    if (f == "Motion")
        return {dimension(name == "translation" ? "L" : "angle")};
    if (f == "Load") {
        if (name == "series")
            return {dimension(record.variant == "couple" ? "energy" : "force")};
        if (name == "acceleration")
            return {dimension("L/T2")};
    }
    if ((f == "Flow" && name == "uniform") || (f == "Gust" && name == "amplitude") ||
        (f == "Convection" && name == "velocity"))
        return {dimension("L/T")};
    if (f == "CoefficientState" || f == "ShellPhysicalState" || f == "Perturbation")
        return {dimension(name == "velocity" || name == "velocities" ? "L/T" : "L")};
    return {};
}
Context element(Context ctx, Size index) {
    auto d = ctx.d;
    switch (ctx.components) {
    case Components::Uniform:
        return ctx;
    case Components::Reaction:
        if (ctx.layout) {
            auto name = text(*ctx.layout);
            check(name == "Fx" || name == "Fy" || name == "Fz" || name == "Mx" || name == "My" ||
                  name == "Mz");
            if (name.front() == 'M')
                d = dimension("energy");
        } else if (index >= 3)
            d = dimension("energy");
        break;
    case Components::BeamLocal:
        if (index == 0)
            d = dimension("L");
        break;
    case Components::Strain:
        if (index >= 3)
            d = {-1, 0, 0, 0};
        break;
    case Components::BeamMatrix:
        if (ctx.row >= 3)
            ++d[0];
        if (index >= 3)
            ++d[0];
        break;
    case Components::SupportMatrix:
        --d[ctx.row >= 3 ? 3 : 0];
        --d[index >= 3 ? 3 : 0];
        break;
    case Components::Explicit:
        check(ctx.layout.has_value());
        d = exponents(*ctx.layout);
        break;
    case Components::Restart:
        check(ctx.layout.has_value());
        return observation(*ctx.layout);
    }
    return {d};
}
} // namespace uvlas::io::schema_detail
