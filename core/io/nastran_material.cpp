#include "io/nastran_material.hpp"

#include "io/nastran_units.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
namespace {
using namespace deck_detail;
constexpr Dimension pressure{-1, 1, -2, 0};
struct Mid {
    U id, target;
    Size card;
};
struct Pid {
    U id;
    Size card;
};
class Compare : public Plan {
    const DeckSelection& deck_;
    const IsotropicLayerSi& layer_;
    Units units_;
    ExternalLimits cap_;
    DocumentBudget& budget_;
    numeric::Array<Mid> mids_;
    numeric::Array<Pid> pids_;
    bool uniform_{true};
    void bounded(const Rational& x) {
        step();
        if (x != 0)
            admit(boost::multiprecision::msb(abs(numerator(x))) < cap_.exact.bits);
        admit(boost::multiprecision::msb(denominator(x)) < cap_.exact.bits);
    }
    std::optional<Rational> read(const BulkCard& card, Size index, Dimension dim) {
        auto raw = field(card, index);
        step(raw.size() + 1);
        if (raw.empty())
            return {};
        const auto bytes = cap_.exact.bits / 8 + 1;
        admit(bytes <= (budget_.capacity - budget_.charged) / 2);
        budget_.charged += bytes * 2;
        return deck_scalar(raw, units_, dim, cap_);
    }
    std::optional<Mat1Si> material(const BulkCard& property, Size index) {
        auto raw = field(property, index);
        if (raw.empty())
            return {};
        auto mid = find(mids_, number(raw), [](const Mid& m) { return m.id; });
        valid(mid->target == layer_.material);
        const auto& c = deck_.cards()[mid->card];
        Mat1Si m{c.id,
                 mid->target,
                 read(c, 1, pressure),
                 read(c, 2, pressure),
                 read(c, 3, {}),
                 read(c, 4, {-3, 1, 0, 0})};
        if (m.young)
            valid(*m.young == layer_.young);
        if (m.shear) {
            const Rational shear = layer_.young / (2 * (1 + layer_.poisson));
            bounded(shear);
            valid(*m.shear == shear);
        }
        if (m.poisson)
            valid(*m.poisson == layer_.poisson);
        if (m.density)
            valid(*m.density == layer_.density);
        return m;
    }
    DeckLayerSi check(const BulkCard& face) {
        // Corner-dependent thickness and offset need their own geometric proof.
        for (Size i = 10; i < face.data.size(); ++i)
            supported(field(face, i).empty());
        auto offset = field(face, face.type == Type::Ctria3 ? 6 : 7);
        supported(offset.empty() || decimal(offset).sign == 0);
        const auto pid = field(face, 1).empty() ? face.id : number(field(face, 1));
        auto entry = find(pids_, pid, [](const Pid& p) { return p.id; });
        const auto& property = deck_.cards()[entry->card];
        supported(property.type == Type::Pshell);
        auto h = read(property, 2, {1, 0, 0, 0});
        if (h)
            valid(uniform_ && *h == layer_.full_thickness.front());
        DeckLayerSi out{face.id,
                        pid,
                        std::move(h),
                        material(property, 1),
                        material(property, 3),
                        material(property, 5),
                        material(property, 10)};
        // MID4, non-unit bending multipliers, explicit transverse correction
        // factors and added mass are not certified by a single-layer check.
        supported(!out.coupling);
        auto bending = read(property, 4, {});
        supported(!bending || *bending == 1);
        supported(field(property, 6).empty());
        auto mass = field(property, 7);
        supported(mass.empty() || decimal(mass).sign == 0);
        return out;
    }

public:
    Compare(const DeckSelection& deck, const IsotropicLayerSi& layer, Units units,
            ExternalLimits cap, DocumentBudget& budget, std::stop_token stop)
        : Plan(budget, cap.work, std::move(stop)),
          deck_(deck),
          layer_(layer),
          units_(units),
          cap_(cap),
          budget_(budget) {}
    numeric::Array<DeckLayerSi> run() {
        bounded(layer_.young);
        bounded(layer_.poisson);
        bounded(layer_.density);
        valid(layer_.young > 0 && layer_.density > 0 && layer_.poisson > -1 &&
              2 * layer_.poisson < 1 && !layer_.full_thickness.empty());
        for (const auto& t : layer_.full_thickness) {
            bounded(t);
            valid(t > 0);
            uniform_ = uniform_ && t == layer_.full_thickness.front();
        }
        const auto cards = deck_.cards();
        Size np = 0, nm = 0, nf = 0;
        for (const auto& c : cards) {
            step();
            if (c.type == Type::Pshell || c.type == Type::Pcomp)
                ++np;
        }
        auto selected = [&](const DeckBinding& binding) {
            const auto kind = cards[binding.card].type;
            return binding.target == layer_.shell && (kind == Type::Ctria3 || kind == Type::Cquad4);
        };
        for (const auto& b : deck_.bindings()) {
            step();
            if (cards[b.card].type == Type::Mat1)
                ++nm;
            if (selected(b))
                ++nf;
        }
        valid(nf > 0);
        numeric::Array<DeckLayerSi> result;
        reserve(pids_, np);
        reserve(mids_, nm);
        reserve(result, nf);
        pids_.reserve(np);
        mids_.reserve(nm);
        result.reserve(nf);
        for (Size i = 0; i < cards.size(); ++i) {
            step();
            if (cards[i].type == Type::Pshell || cards[i].type == Type::Pcomp)
                pids_.push_back({cards[i].id, i});
        }
        for (const auto& b : deck_.bindings()) {
            step();
            if (cards[b.card].type == Type::Mat1)
                mids_.push_back({cards[b.card].id, b.target, b.card});
        }
        auto compare = [&](const auto& a, const auto& b) {
            step();
            return a.id < b.id;
        };
        std::sort(mids_.begin(), mids_.end(), compare);
        std::sort(pids_.begin(), pids_.end(), compare);
        for (const auto& b : deck_.bindings()) {
            step();
            if (selected(b))
                result.push_back(check(cards[b.card]));
        }
        step(0);
        return result;
    }
};
} // namespace
numeric::Result<numeric::Array<DeckLayerSi>>
nastran_material(const DeckSelection& deck, const CheckedJson& table, const IsotropicLayerSi& layer,
                 ExternalLimits cap, DocumentBudget& budget, std::stop_token stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    return Compare(deck, layer, deck_units(deck, table), cap, budget, std::move(stop)).run();
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "deck.material"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "deck.material"});
} catch (...) {
    return std::unexpected(numeric::Failure{Code::InvalidInput, "deck.material"});
}
} // namespace uvlas::io
