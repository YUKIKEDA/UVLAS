#include "io/nastran_si.hpp"

#include "io/nastran_detail.hpp"
#include "io/si_read.hpp"

#include <string>

namespace uvlas::io {
namespace {
using namespace deck_detail;
using Z = boost::multiprecision::cpp_int;
bool same(InputDocument::Identity a, InputDocument::Identity b) {
    return a.source.value == b.source.value && a.bytes == b.bytes && a.digest == b.digest &&
           a.envelope == b.envelope;
}
Text field(const BulkCard& c, Size i) {
    return i < c.data.size() ? c.data[i].text : Text{};
}
U system_id(const BulkCard& c, Size i) {
    auto v = field(c, i);
    return v.empty() ? 0 : number(v);
}
class Coordinates : public Plan {
    DocumentBudget& budget_;
    Units units_;
    ExternalLimits cap_;
    std::span<const BulkCard> cards_;
    struct FrameIndex {
        U id;
        Size row;
        Size result;
    };
    std::vector<FrameIndex> frames_;
    std::vector<Size> chain_;
    std::vector<FrameSi>& result_;
    Rational length(Text v) {
        step(v.size() + 1);
        if (v.empty())
            return 0;
        admit(v.size() <= cap_.token.bytes);
        auto value = decimal(v);
        if (!value.sign)
            return 0;
        auto last = std::find(value.digits.begin(), value.digits.end(), char{});
        std::string token;
        if (value.sign < 0)
            token.push_back('-');
        token.append(value.digits.begin(), last);
        token.push_back('e');
        token += std::to_string(value.exponent - static_cast<int>(last - value.digits.begin()));
        auto recipe = SiRecipe::make(DecimalLiteral{token}, units_, {1, 0, 0, 0}, cap_.token);
        if (!recipe)
            throw recipe.error().code;
        auto exact = recipe->materialize(cap_.exact);
        if (!exact)
            throw exact.error().code;
        return std::move(*exact);
    }
    Rational bounded(Rational q) {
        step();
        if (q != 0)
            admit(boost::multiprecision::msb(abs(numerator(q))) < cap_.exact.bits);
        admit(boost::multiprecision::msb(denominator(q)) < cap_.exact.bits);
        return q;
    }
    DeckPoint difference(const DeckPoint& a, const DeckPoint& b) {
        return {bounded(a[0] - b[0]), bounded(a[1] - b[1]), bounded(a[2] - b[2])};
    }
    DeckPoint cross(const DeckPoint& a, const DeckPoint& b) {
        return {bounded(a[1] * b[2] - a[2] * b[1]), bounded(a[2] * b[0] - a[0] * b[2]),
                bounded(a[0] * b[1] - a[1] * b[0])};
    }
    DeckPoint unit(DeckPoint p) {
        const auto r = bounded(p[0] * p[0] + p[1] * p[1] + p[2] * p[2]);
        if (r == 0)
            throw Code::GeometryInvalid;
        const Z n = sqrt(numerator(r)), d = sqrt(denominator(r));
        if (n * n != numerator(r) || d * d != denominator(r))
            throw Code::PrecisionUnresolved;
        const Rational scale(d, n);
        for (auto& x : p)
            x = bounded(x * scale);
        return p;
    }
    DeckPoint position(const BulkCard& c, Size offset, const DeckFrame& parent) {
        auto p = parent.origin;
        for (Size i = 0; i < 3; ++i) {
            const auto x = length(field(c, offset + i));
            for (Size j = 0; j < 3; ++j)
                p[j] = bounded(p[j] + x * parent.axes[i][j]);
        }
        return p;
    }
    const DeckFrame& resolve(U id) {
        chain_.clear();
        Size parent = 0;
        while (id) {
            step();
            auto it = find(frames_, id, [](const auto& x) { return x.id; });
            if (it->result) {
                parent = it->result;
                break;
            }
            valid(chain_.size() < frames_.size());
            chain_.push_back(static_cast<Size>(it - frames_.begin()));
            id = system_id(cards_[it->row], 1);
        }
        while (!chain_.empty()) {
            step();
            auto& index = frames_[chain_.back()];
            chain_.pop_back();
            const auto& c = cards_[index.row];
            const auto& base = result_[parent].frame;
            auto a = position(c, 2, base);
            const auto z = unit(difference(position(c, 5, base), a));
            const auto y = unit(cross(z, difference(position(c, 8, base), a)));
            auto x = cross(y, z);
            parent = result_.size();
            result_.push_back({index.id, {std::move(a), {std::move(x), y, z}}});
            index.result = parent;
        }
        return result_[parent].frame;
    }

public:
    Coordinates(const DeckSelection& deck, Units units, ExternalLimits cap, DocumentBudget& budget,
                std::stop_token stop, std::vector<FrameSi>& result)
        : Plan(budget, cap.work, stop),
          budget_(budget),
          units_(units),
          cap_(cap),
          cards_(deck.cards()),
          result_(result) {}
    void run(std::vector<GridSi>& grids, std::span<const DeckBinding> bindings,
             std::vector<DeckFaceSi>& faces) {
        Size m = 0, n = 0;
        for (const auto& c : cards_) {
            step();
            supported(c.type != BulkType::Cord2C && c.type != BulkType::Cord2S);
            if (c.type == BulkType::Grid)
                ++n;
            if (c.type == BulkType::Cord2R)
                ++m;
        }
        reserve(grids, n);
        reserve(result_, m + 1);
        reserve(frames_, m);
        reserve(chain_, m);
        // Charge numerator and denominator storage for all retained coordinates.
        const U limb = cap_.exact.bits / 8 + 1;
        const auto charge = [&](U count, U factors) {
            const auto left = budget_.capacity - budget_.charged;
            admit(count <= left / limb / factors);
            budget_.charged += count * limb * factors;
        };
        charge(n, 6);
        charge(m + 1, 24);
        grids.reserve(n);
        result_.reserve(m + 1);
        frames_.reserve(m);
        chain_.reserve(m);
        result_.push_back({0, {{}, {DeckPoint{1, 0, 0}, DeckPoint{0, 1, 0}, DeckPoint{0, 0, 1}}}});
        for (Size i = 0; i < cards_.size(); ++i) {
            step();
            if (cards_[i].type == BulkType::Cord2R)
                frames_.push_back({cards_[i].id, i, 0});
        }
        std::sort(frames_.begin(), frames_.end(), [&](auto& a, auto& b) {
            step();
            return a.id < b.id;
        });
        for (const auto& x : frames_)
            resolve(x.id);
        for (const auto& c : cards_) {
            step();
            if (c.type == BulkType::Grid)
                grids.push_back({c.id, position(c, 2, resolve(system_id(c, 1))), system_id(c, 5)});
        }
        std::sort(grids.begin(), grids.end(), [&](const auto& a, const auto& b) {
            step();
            return a.grid < b.grid;
        });
        reserve(faces, bindings.size());
        faces.reserve(bindings.size());
        for (const auto& binding : bindings) {
            step();
            const auto& card = cards_[binding.card];
            if (card.type != BulkType::Ctria3 && card.type != BulkType::Cquad4)
                continue;
            auto& face = faces.emplace_back(
                DeckFaceSi{binding, card.id, card.type == BulkType::Ctria3 ? 3U : 4U, {}});
            for (Size i = 0; i < face.count; ++i) {
                auto node =
                    find(grids, number(field(card, i + 2)), [](const GridSi& x) { return x.grid; });
                face.indices[i] = static_cast<Size>(node - grids.begin());
            }
        }
        step(0);
    }
};
} // namespace
numeric::Result<DeckCoordinates> nastran_coordinates(const DeckSelection& deck,
                                                     const CheckedJson& table,
                                                     ExternalLimits limits, DocumentBudget& budget,
                                                     std::stop_token stop) noexcept try {
    const auto id = table.document().identity();
    if (stop.stop_requested())
        throw Code::Cancelled;
    if (!id || !table.document().root() || deck.bytes().empty() ||
        !same(deck.origin().parent, table.parent()) || !same(deck.origin().sidecar, *id))
        throw Code::StaleGeneration;
    DeckCoordinates out(deck.origin());
    auto units = read_detail::read_units(*table.document().root());
    Coordinates(deck, units, limits, budget, stop, out.frames_)
        .run(out.grids_, deck.bindings(), out.faces_);
    return out;
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "deck.coordinates"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "deck.coordinates"});
} catch (...) {
    return std::unexpected(numeric::Failure{Code::InvalidInput, "deck.coordinates"});
}
} // namespace uvlas::io
