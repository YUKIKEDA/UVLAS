#include "io/nastran_detail.hpp"

namespace uvlas::io::deck_detail {
using enum Type;
Space domain(Type type) {
    switch (type) {
    case Grid:
        return Space::Grid;
    case Cord2R:
    case Cord2S:
    case Cord2C:
        return Space::Coord;
    case Mat1:
    case Mat8:
        return Space::Material;
    case Pshell:
    case Pcomp:
    case Pbeam:
        return Space::Property;
    case Spc:
    case Spc1:
        return Space::Direct;
    case Spcadd:
        return Space::Combination;
    default:
        return Space::Element;
    }
}
unsigned mask(Text v) {
    unsigned bits = 0;
    for (char c : v) {
        valid(c >= '1' && c <= '6');
        auto bit = 1U << (c - '1');
        valid(!(bits & bit));
        bits |= bit;
    }
    valid(bits != 0);
    return bits;
}
namespace {
bool integer(Text text) {
    if (text.starts_with('+') || text.starts_with('-'))
        text.remove_prefix(1);
    return !text.empty() && text.find_first_not_of("0123456789") == Text::npos;
}
// Exactly compare bounded station fractions without passing through a double.
struct Decimal {
    int sign{};
    std::array<char, 80> digits{};
    int exponent{};
    bool operator==(const Decimal&) const = default;
};
Decimal decimal(Text v) {
    valid(v.size() <= 80);
    Decimal value{};
    bool negative = v.starts_with('-');
    if (negative || v.starts_with('+'))
        v.remove_prefix(1);
    bool point = false, has = false;
    Size significant = 0;
    while (!v.empty()) {
        char c = v.front();
        if (c == '.' && !point)
            point = true;
        else if (c >= '0' && c <= '9') {
            has = true;
            if (point)
                --value.exponent;
            if (c != '0' || significant)
                value.digits[significant++] = c;
        } else
            break;
        v.remove_prefix(1);
    }
    valid(has);
    if (!v.empty()) {
        if (Text("DdEe").contains(v.front()))
            v.remove_prefix(1);
        bool minus = v.starts_with('-');
        if (minus || v.starts_with('+'))
            v.remove_prefix(1);
        valid(!v.empty());
        int exp = 0;
        for (char c : v) {
            valid(c >= '0' && c <= '9');
            admit(exp < 100000000);
            exp = 10 * exp + (c - '0');
        }
        value.exponent += minus ? -exp : exp;
    }
    if (!significant)
        return {};
    value.sign = negative ? -1 : 1;
    value.exponent += static_cast<int>(significant);
    while (significant && value.digits[significant - 1] == '0')
        value.digits[--significant] = 0;
    return value;
}
} // namespace
Size Reader::lookup(Key key) {
    return find(ids_, key, [](const auto& v) { return v.key; })->row;
}
void Reader::verify() {
    std::sort(ids_.begin(), ids_.end(), [&](auto& a, auto& b) {
        step();
        return a.key == b.key ? a.row < b.row : a.key < b.key;
    });
    for (Size i = 1; i < ids_.size(); ++i) {
        locate(out_.cards_[ids_[i].row].data[0]);
        valid(ids_[i].key.space == Space::Direct || ids_[i].key != ids_[i - 1].key);
    }
    for (auto& card : out_.cards_) {
        step(card.data.size());
        validate(card);
    }
    // Follow RID links iteratively. No input-controlled recursion depth.
    std::vector<Size> seen;
    room(seen, ids_.size());
    seen.resize(ids_.size(), SIZE_MAX);
    for (Size i = 0; i < ids_.size(); ++i) {
        if (domain(out_.cards_[i].type) != Space::Coord)
            continue;
        Size at = i;
        while (true) {
            step();
            auto& card = out_.cards_[at];
            locate(card.data[1]);
            valid(seen[at] != i);
            if (seen[at] != SIZE_MAX)
                break;
            seen[at] = i;
            auto rid = card.data[1].text;
            if (rid.empty() || number(rid) == 0)
                break;
            at = lookup({Space::Coord, number(rid)});
        }
    }
}
void Reader::validate(const BulkCard& card) {
    auto data = card.data;
    locate(card.name);
    while (!data.empty() && data.back().text.empty())
        data = data.first(data.size() - 1);
    const Size last = data.size();
    // Data numbering starts at one, excluding the card name.
    auto val = [&](Size n) {
        if (n > last) {
            locate(card.name);
            return Text{};
        }
        locate(data[n - 1]);
        return data[n - 1].text;
    };
    auto ref = [&](Size n, Space kind) {
        auto id = number(val(n));
        lookup({kind, id});
        return id;
    };
    auto coord = [&](Size n) {
        if (!val(n).empty() && number(val(n)))
            ref(n, Space::Coord);
    };
    auto numeric = [&](Size from, Size to) {
        for (Size i = from; i <= to; ++i)
            if (!val(i).empty())
                decimal(val(i));
    };
    auto distinct = [&](Size from, Size to, Space kind) {
        for (Size j = from; j <= to; ++j) {
            auto id = ref(j, kind);
            for (Size i = from; i < j; ++i) {
                step();
                valid(number(data[i - 1].text) != id);
            }
        }
    };
    auto material = [&](Size n) {
        return out_.cards_[lookup({Space::Material, number(val(n))})].type;
    };
    switch (card.type) {
    case Grid:
        valid(last <= 8);
        coord(2);
        numeric(3, 5);
        supported(val(6) != "-1");
        coord(6);
        if (!val(7).empty())
            mask(val(7));
        supported(val(8).empty() || number(val(8)) == 0);
        break;
    case Cord2R:
    case Cord2C:
    case Cord2S:
        valid(last == 11);
        coord(2);
        for (Size i = 3; i <= 11; ++i)
            decimal(val(i));
        break;
    case Mat1:
        valid(last <= 12);
        valid(static_cast<int>(!val(2).empty()) + static_cast<int>(!val(3).empty()) +
                  static_cast<int>(!val(4).empty()) >=
              2);
        numeric(2, 11);
        coord(12);
        break;
    case Mat8:
        valid(last <= 19);
        for (Size i = 2; i <= 4; ++i)
            decimal(val(i));
        numeric(5, 19);
        break;
    case Pshell: {
        valid(last <= 11);
        bool found = false;
        for (Size i : {2U, 4U, 6U, 11U}) {
            if (val(i).empty())
                continue;
            supported(val(i) != "-1");
            supported(material(i) == Mat1);
            found = true;
        }
        valid(found);
        for (Size i : {3U, 5U, 7U, 8U, 9U, 10U})
            if (!val(i).empty())
                decimal(val(i));
        break;
    }
    case Pcomp:
        valid(last >= 10);
        numeric(2, 4);
        numeric(6, 7);
        supported(val(5).empty() || val(5) == "HILL" || val(5) == "HOFF" || val(5) == "TSAI" ||
                  val(5) == "STRN");
        supported(val(8).empty() || val(8) == "SYM");
        for (Size i = 9; i <= last; i += 4) {
            if (i == 9 || !val(i).empty())
                material(i);
            if (i == 9 || !val(i + 1).empty())
                valid(decimal(val(i + 1)).sign > 0);
            if (!val(i + 2).empty())
                decimal(val(i + 2));
            valid(val(i + 3).empty() || val(i + 3) == "YES" || val(i + 3) == "NO");
        }
        break;
    case Pbeam: {
        supported(material(2) == Mat1);
        for (Size i = 3; i <= 5; ++i)
            valid(decimal(val(i)).sign > 0);
        numeric(6, 8);
        if (!val(7).empty())
            valid(decimal(val(7)).sign >= 0);
        auto station = [&](Size n) {
            return val(n) == "YES" || val(n) == "YESA" || val(n) == "NO";
        };
        Size n = 9;
        if (last >= n && !station(n)) {
            numeric(n, n + 7);
            n += 8;
        }
        std::array<Decimal, 10> positions{};
        Size count = 0;
        bool tip = false;
        while (station(n)) {
            valid(count < positions.size());
            auto x = decimal(val(n + 1));
            valid(x.sign > 0 && (x.exponent <= 0 || x == decimal("1")));
            for (Size j = 0; j < count; ++j)
                valid(positions[j] != x);
            positions[count++] = x;
            tip = tip || x == decimal("1");
            numeric(n + 2, n + 7);
            if (val(n) == "YES") {
                valid(card.data.size() >= n + 8);
                numeric(n + 8, n + 15);
                n += 8;
            }
            n += 8;
        }
        valid(count == 0 || tip);
        valid(last < n + 16);
        numeric(n, last);
        break;
    }
    case Ctria3:
    case Cquad4:
    case Cbeam: {
        auto pid = val(2).empty() ? card.id : number(val(2));
        auto prop = out_.cards_[lookup({Space::Property, pid})].type;
        if (card.type == Cbeam) {
            valid(prop == Pbeam && last <= 18);
            distinct(3, 4, Space::Grid);
            if (integer(val(5))) {
                auto g0 = ref(5, Space::Grid);
                valid(g0 != number(val(3)) && g0 != number(val(4)) && val(6).empty() &&
                      val(7).empty());
            } else {
                valid(!val(5).empty() || !val(6).empty() || !val(7).empty());
                numeric(5, 7);
            }
            auto mode = val(8);
            supported(mode.empty() ||
                      (mode.size() == 3 && Text("BG").contains(mode[0]) &&
                       Text("GO").contains(mode[1]) && Text("GO").contains(mode[2])));
            for (Size i : {9U, 10U})
                if (!val(i).empty())
                    valid(mask(val(i)) != 63);
            numeric(11, 16);
            for (Size i : {17U, 18U})
                if (!val(i).empty() && number(val(i)))
                    ref(i, Space::Grid);
        } else {
            const Size nodes = card.type == Ctria3 ? 3 : 4;
            valid(prop == Pshell || prop == Pcomp);
            distinct(3, 2 + nodes, Space::Grid);
            Size axis = 3 + nodes;
            if (integer(val(axis)))
                coord(axis);
            else
                numeric(axis, axis);
            numeric(axis + 1, axis + 1);
            for (Size j = axis + 2; j <= 9; ++j)
                valid(val(j).empty());
            valid(last <= 10 + nodes);
            auto ratio = val(10).empty() ? 0 : number(val(10));
            valid(ratio <= 1);
            bool all_zero = true;
            for (Size j = 11; j <= 10 + nodes; ++j) {
                if (val(j).empty()) {
                    all_zero = false;
                    continue;
                }
                auto s = decimal(val(j)).sign;
                valid(s > 0 || (!ratio && s == 0));
                if (s)
                    all_zero = false;
            }
            valid(!all_zero);
        }
        break;
    }
    case Conm2:
        valid(last <= 14);
        ref(2, Space::Grid);
        if (val(3) != "-1")
            coord(3);
        numeric(4, 7);
        valid(val(8).empty());
        numeric(9, 14);
        break;
    case Rbe2: {
        auto grid = ref(2, Space::Grid);
        mask(val(3));
        Size end = last;
        while (end > 3 && !integer(val(end))) {
            decimal(val(end));
            --end;
        }
        valid(end >= 4 && last - end <= 2);
        distinct(4, end, Space::Grid);
        for (Size i = 4; i <= end; ++i)
            valid(number(val(i)) != grid);
        break;
    }
    case Spc:
        numeric(4, 4);
        numeric(7, 7);
        expand(card);
        break;
    case Spc1:
        expand(card);
        break;
    case Spcadd:
        valid(last >= 2);
        distinct(2, last, Space::Direct);
        for (Size i = 2; i <= last; ++i) {
            Key key{Space::Combination, number(val(i))};
            auto it = std::lower_bound(ids_.begin(), ids_.end(), key, [&](auto v, Key k) {
                step();
                return v.key < k;
            });
            valid(it == ids_.end() || it->key != key);
        }
        break;
    }
}
} // namespace uvlas::io::deck_detail
