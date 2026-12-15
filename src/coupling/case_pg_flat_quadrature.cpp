#include "case_pg_flat_quadrature.hpp"

#include "structure/pg_reference_arithmetic.hpp"

#include <charconv>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace schema = io::schema;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_take;
using pg::detail::ReferenceArithmetic;
using R = pg::ExactRational;

constexpr auto operation = core::Operation::PrepareModel;
// Frozen V1 numerators over 2^24, from the positive_rational_rules witness.
// Product certification uses integer operations starting from the published numerators.
constexpr std::array<std::uint32_t, 9> nodes_8{127442,   1123860,  2996515,  5519535, 8388608,
                                               11257681, 13780701, 15653356, 16649774};
constexpr std::array<std::uint32_t, 10> nodes_9{103278,  914304,   2456966,  4580260,  7076341,
                                                9700875, 12196956, 14320250, 15862912, 16673938};
constexpr std::array<std::uint32_t, 37> nodes_36{
    7558,     67944,    188280,   367700,   604911,   898203,   1245464,  1644191,
    2091512,  2584204,  3118717,  3691199,  4297526,  4933330,  5594029,  6274863,
    6970926,  7677204,  8388608,  9100012,  9806290,  10502353, 11183187, 11843886,
    12479690, 13086017, 13658499, 14193012, 14685704, 15133025, 15531752, 15879013,
    16172305, 16409516, 16588936, 16709272, 16769658};
constexpr std::array<std::uint32_t, 38> nodes_37{
    7166,     64420,    178536,   348736,   573856,   852358,   1182341,  1561550,
    1987395,  2456966,  2967057,  3514182,  4094605,  4704360,  5339282,  5995034,
    6667137,  7350999,  8041949,  8735267,  9426217,  10110079, 10782182, 11437934,
    12072856, 12682611, 13263034, 13810159, 14320250, 14789821, 15215666, 15594875,
    15924858, 16203360, 16428480, 16598680, 16712796, 16770050};
constexpr std::array<std::uint32_t, 39> nodes_38{
    6803,     61162,    169528,   331198,   545123,   809916,   1123860,  1484919,
    1890751,  2338723,  2825932,  3349217,  3905184,  4490227,  5100554,  5732204,
    6381083,  7042981,  7713605,  8388608,  9063611,  9734235,  10396133, 11045012,
    11676662, 12286989, 12872032, 13427999, 13951284, 14438493, 14886465, 15292297,
    15653356, 15967300, 16232093, 16446018, 16607688, 16716054, 16770413};

constexpr std::array<std::span<const std::uint32_t>, 5> rule_nodes{nodes_8, nodes_9, nodes_36,
                                                                   nodes_37, nodes_38};
constexpr auto maximum_nodes = nodes_38.size();

R fraction(std::uint32_t numerator, std::string_view denominator, ReferenceArithmetic& math) {
    // uint32_t uses at most 10 decimal digits.
    std::array<char, 10> storage{};
    const char* end = std::to_chars(storage.data(), storage.data() + storage.size(), numerator).ptr;
    math.charge();
    return partition_take(
        R::from_integer_pair({storage.data(), static_cast<std::size_t>(end - storage.data())},
                             denominator, math.leaf_limits, math.plan));
}

template <class Node>
void certify(std::span<const Node> rule, std::span<const R> integrals, const R& one,
             ReferenceArithmetic& math) {
    std::array<R, maximum_nodes> powers;
    const R* previous = nullptr;
    for (std::size_t i = 0; i < rule.size(); ++i) {
        const auto& node = rule[i];
        if (node.coordinate.sign() <= 0 || math.compare(node.coordinate, one) >= 0 ||
            node.weight.sign() <= 0 ||
            (previous != nullptr && math.compare(*previous, node.coordinate) >= 0))
            partition_fail(core::FailureCode::PrecisionUnresolved);
        previous = &node.coordinate;
        powers[i] = math.copy(node.weight);
    }
    for (std::size_t degree = 0; degree < rule.size(); ++degree) {
        R moment;
        for (std::size_t i = 0; i < rule.size(); ++i) {
            moment = math.add(moment, powers[i]);
            if (degree + 1 < rule.size())
                powers[i] = math.mul(powers[i], rule[i].coordinate);
        }
        if (moment != integrals[degree])
            partition_fail(core::FailureCode::PrecisionUnresolved);
    }
}

template <class Node>
void construct(std::span<const std::uint32_t> numerators, std::span<Node> rule,
               ReferenceArithmetic& math) {
    const auto one = math.constant("1");
    std::array<R, maximum_nodes> integrals;
    std::array<R, maximum_nodes + 1> polynomial;
    polynomial[0] = math.copy(one);
    for (std::size_t i = 0; i < rule.size(); ++i) {
        auto& position = rule[i].coordinate;
        position = fraction(numerators[i], "16777216", math);
        integrals[i] = math.div(one, fraction(static_cast<std::uint32_t>(i + 1), "1", math));
        // Multiply the monic node polynomial by (u - position) in place.
        polynomial[i + 1] = math.copy(polynomial[i]);
        for (std::size_t k = i; k > 0; --k)
            polynomial[k] = math.sub(polynomial[k - 1], math.mul(position, polynomial[k]));
        polynomial[0] = math.neg(math.mul(position, polynomial[0]));
    }

    for (auto& selected : rule) {
        auto coefficient = math.copy(one);
        auto integral = math.copy(integrals[rule.size() - 1]);
        // Synthetic division of the node polynomial by (u - selected.coordinate).
        for (std::size_t k = rule.size() - 1; k > 0; --k) {
            coefficient = math.add(polynomial[k], math.mul(selected.coordinate, coefficient));
            integral = math.add(integral, math.mul(coefficient, integrals[k - 1]));
        }
        auto divisor = math.copy(one);
        for (const auto& other : rule) {
            if (&other != &selected)
                divisor = math.mul(divisor, math.sub(selected.coordinate, other.coordinate));
        }
        selected.weight = math.div(integral, divisor);
    }
    certify(std::span<const Node>{rule}, integrals, one, math);
}

io::SchemaIdentity validate_case(const io::SiCase& source) {
    const auto& checked = partition_take(source.source_case()).get();
    const auto root = partition_take(checked.root());
    const auto analysis = root.analysis.record();
    const auto& numerics = root.numerics.record();
    const auto declared = numerics.quadrature.record().structure.record();
    const auto* statics = std::get_if<schema::AnalysisStatic>(&analysis);
    const auto* quadrature = std::get_if<schema::StructuralQuadratureActive>(&declared);
    const auto* transient = std::get_if<schema::AnalysisTransient>(&analysis);
    const bool structure = statics && statics->physics.selected() ==
                                          decltype(statics->physics.selected())::ItemStructural;
    const bool evolving = transient && transient->physics.selected() !=
                                           decltype(transient->physics.selected())::ItemAerodynamic;
    if ((!structure && !evolving) || quadrature == nullptr)
        partition_fail(core::FailureCode::Unsupported);
    // The first flat equilibrium profile has one qualified pair of FD-10 rule requests.
    if (quadrature->surface_degree.unsigned_value() != 36 ||
        quadrature->thickness_points.unsigned_value() != 9 ||
        quadrature->independent_surface_degree.unsigned_value() != 37 ||
        quadrature->independent_thickness_points.unsigned_value() != 10)
        partition_fail(core::FailureCode::PrecisionUnresolved);
    return partition_take(checked.identity());
}
} // namespace

CasePgFlatQuadratureView::Line
CasePgFlatQuadratureView::bind(std::span<const Node> nodes) noexcept {
    return [nodes]<std::size_t... I>(std::index_sequence<I...>) {
        // Inactive entries are outside every exposed span.
        return Line{{structure::PgLineQuadratureNode{nodes[I % nodes.size()].coordinate,
                                                     nodes[I % nodes.size()].weight}...},
                    static_cast<unsigned>(nodes.size())};
    }(std::make_index_sequence<maximum_nodes>{});
}

structure::PgVolumeProductRule CasePgFlatQuadratureView::volume() const& noexcept {
    return {std::span{radial_.nodes}.first(radial_.count),
            std::span{transverse_.nodes}.first(transverse_.count),
            std::span{depth_.nodes}.first(depth_.count)};
}

CasePgLateralTractionRule CasePgFlatQuadratureView::lateral() const& noexcept {
    return {std::span{transverse_.nodes}.first(transverse_.count),
            std::span{depth_.nodes}.first(depth_.count)};
}

unsigned CasePgFlatQuadratureView::surface_degree() const noexcept {
    return transverse_.count - 1;
}

unsigned CasePgFlatQuadratureView::thickness_degree() const noexcept {
    return depth_.count - 1;
}

core::Result<CasePgFlatQuadrature>
CasePgFlatQuadrature::prepare(const io::SiCase& source, const pg::PgReferenceLimits& limits,
                              core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<CasePgFlatQuadrature> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                const auto identity = validate_case(source);
                std::uint64_t count = 0;
                for (const auto line : rule_nodes)
                    count += line.size();
                // All retained coordinates and weights, polynomial + integrals + powers,
                // and a bounded set of scalar temporaries used by synthetic division.
                constexpr std::uint64_t live_scratch = 3 * maximum_nodes + 1 + 8;
                math.admit(2 * count + live_scratch);
                math.visit(count);
                std::array<Storage, RuleCount> rules;
                for (std::size_t i = 0; i < rules.size(); ++i) {
                    rules[i] = partition_take(memory.allocate<CasePgFlatQuadratureView::Node>(
                        partition_index(rule_nodes[i].size()), operation));
                    construct(rule_nodes[i], rules[i].values(), math);
                }
                return CasePgFlatQuadrature{identity, std::move(rules), math.info()};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<CasePgFlatQuadratureView> CasePgFlatQuadrature::rule(Slot radial, Slot transverse,
                                                                  Slot depth) const noexcept {
    if (rules_[radial].size() == 0 || rules_[transverse].size() == 0 || rules_[depth].size() == 0)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    return CasePgFlatQuadratureView{rules_[radial].values(), rules_[transverse].values(),
                                    rules_[depth].values()};
}

core::Result<CasePgFlatQuadratureView> CasePgFlatQuadrature::primary() const& noexcept {
    return rule(HigherSurface, Surface, Thickness);
}

core::Result<CasePgFlatQuadratureView> CasePgFlatQuadrature::independent() const& noexcept {
    return rule(HighestSurface, HigherSurface, IndependentThickness);
}

} // namespace uvlas::coupling::detail
