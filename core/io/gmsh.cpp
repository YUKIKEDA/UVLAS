#include "io/gmsh_detail.hpp"
#include "numeric/owned_array.hpp"

#include <charconv>

namespace uvlas::io::gmsh_detail {
namespace {
struct Counts {
    U names{}, entities{}, members{}, nodes{}, elements{}, blocks{};
};
struct Block {
    EntityTag key;
    Size byte;
};
bool space(char c) {
    return c == ' ' || c == '\n' || c == '\r' || c == '\t' || c == '\v' || c == '\f';
}
bool digit(char c) {
    return c >= '0' && c <= '9';
}
} // namespace
class Parser : public Plan {
    const MeshLimits limits_;
    MeshIssue& issue_;
    GmshMesh mesh_;
    Text input_;
    Size pos_{};
    Counts used_;
    numeric::Array<Block> blocks_;
    bool store_{};
    void skip() {
        while (pos_ < input_.size() && space(input_[pos_])) {
            step();
            ++pos_;
        }
        issue_.byte = pos_;
    }
    Text token() {
        skip();
        auto start = pos_;
        while (pos_ < input_.size() && !space(input_[pos_])) {
            step();
            ++pos_;
        }
        valid(pos_ != start);
        return input_.substr(start, pos_ - start);
    }
    Text quoted() {
        skip();
        valid(pos_ < input_.size() && input_[pos_] == '"');
        const auto first = ++pos_;
        while (pos_ < input_.size() && input_[pos_] != '"') {
            step();
            const char ch = input_[pos_++];
            valid(ch != '\n' && ch != '\r' && ch != 0);
        }
        valid(pos_ < input_.size());
        auto name = input_.substr(first, pos_ - first);
        ++pos_;
        valid(pos_ == input_.size() || space(input_[pos_]));
        return name;
    }
    U number(Text word) {
        U n{};
        auto [end, error] = std::from_chars(word.data(), word.data() + word.size(), n);
        valid(error == std::errc{} && end == word.data() + word.size());
        return n;
    }
    U count() {
        return number(token());
    }
    U id() {
        auto tag = count();
        valid(tag != 0);
        return tag;
    }
    int small(bool signed_tag = false) {
        auto t = token();
        bool reversed = signed_tag && t.starts_with('-');
        if (reversed)
            t.remove_prefix(1);
        auto tag = number(t);
        valid(tag > 0 && tag <= INT32_MAX);
        return reversed ? -static_cast<int>(tag) : static_cast<int>(tag);
    }
    int dimension() {
        auto dim = count();
        valid(dim <= 3);
        return static_cast<int>(dim);
    }
    Text decimal() {
        auto original = token(), remaining = original;
        auto sign = [&] {
            if (remaining.starts_with('-') || remaining.starts_with('+'))
                remaining.remove_prefix(1);
        };
        auto digits = [&] {
            Size n = 0;
            while (!remaining.empty() && digit(remaining.front())) {
                remaining.remove_prefix(1);
                ++n;
            }
            return n;
        };
        sign();
        auto n = digits();
        if (remaining.starts_with('.')) {
            remaining.remove_prefix(1);
            n += digits();
        }
        valid(n > 0);
        if (remaining.starts_with('e') || remaining.starts_with('E')) {
            remaining.remove_prefix(1);
            sign();
            valid(digits() > 0);
        }
        valid(remaining.empty());
        return original;
    }
    void add(U& amount, U n, U maximum) {
        admit(n <= maximum - amount);
        amount += n;
    }
    void names() {
        auto n = count();
        add(used_.names, n, limits_.names);
        for (U i = 0; i < n; ++i) {
            EntityTag key{dimension(), small()};
            auto name = quoted();
            if (store_)
                mesh_.names_.push_back({key, name});
        }
    }
    std::span<const int> links(bool oriented) {
        auto n = count();
        add(used_.members, n, limits_.memberships);
        auto start = mesh_.memberships_.size();
        for (U i = 0; i < n; ++i) {
            auto key = small(oriented);
            if (store_)
                mesh_.memberships_.push_back(key);
        }
        if (!store_)
            return {};
        return std::span{mesh_.memberships_}.subspan(start);
    }
    void entities() {
        mesh_.defined_ = true;
        std::array<U, 4> counts{};
        for (auto& n : counts) {
            n = count();
            add(used_.entities, n, limits_.entities);
        }
        for (Size d = 0; d < counts.size(); ++d)
            for (U i = 0; i < counts[d]; ++i) {
                MeshEntity v{{static_cast<int>(d), small()}};
                for (Size k = 0; k < (d ? 6U : 3U); ++k)
                    v.bounds[k] = decimal();
                v.physical = links(false);
                if (d)
                    v.boundary = links(true);
                if (store_)
                    mesh_.entities_.push_back(v);
            }
    }
    void blocks(bool nodes) {
        auto blocks = count(), total = count(), lo = count(), hi = count();
        if (nodes)
            add(used_.nodes, total, limits_.nodes);
        else
            add(used_.elements, total, limits_.elements);
        U done = 0, minimum = UINT64_MAX, maximum = 0;
        for (U b = 0; b < blocks; ++b) {
            EntityTag owner{dimension(), small()};
            ++used_.blocks;
            if (store_ && mesh_.defined_)
                blocks_.push_back({owner, *issue_.byte});
            auto type = count();
            Size arity = 0;
            if (nodes)
                valid(type <= 1);
            else {
                valid(type > 0);
                switch (type) {
                case 15:
                    arity = 1;
                    break;
                case 1:
                    arity = 2;
                    break;
                case 2:
                    arity = 3;
                    break;
                case 3:
                    arity = 4;
                    break;
                default:
                    throw Code::Unsupported;
                }
                valid(owner.dimension == (arity == 1 ? 0 : arity == 2 ? 1 : 2));
            }
            auto n = count();
            valid(n <= total - done);
            done += n;
            auto start = mesh_.nodes_.size();
            for (U i = 0; i < n; ++i) {
                auto tag = id();
                minimum = std::min(minimum, tag);
                maximum = std::max(maximum, tag);
                if (nodes) {
                    if (store_)
                        mesh_.nodes_.push_back({tag, owner});
                } else {
                    MeshElement element{tag, owner, static_cast<int>(type), arity};
                    for (Size j = 0; j < arity; ++j) {
                        auto key = id();
                        for (Size k = 0; k < j; ++k)
                            valid(key != element.nodes[k]);
                        element.nodes[j] = key;
                    }
                    if (store_)
                        mesh_.elements_.push_back(element);
                }
            }
            if (nodes)
                for (U i = 0; i < n; ++i) {
                    std::array<Text, 3> xyz{}, uv{};
                    for (auto& coordinate : xyz)
                        coordinate = decimal();
                    if (type)
                        for (Size j = 0; j < static_cast<Size>(owner.dimension); ++j)
                            uv[j] = decimal();
                    if (store_) {
                        auto& node = mesh_.nodes_[start + i];
                        node.position = xyz;
                        node.parameters = uv;
                    }
                }
        }
        valid(token() == (nodes ? "$EndNodes" : "$EndElements"));
        issue_.byte = pos_;
        valid(done == total && lo == (done ? minimum : 0) && hi == maximum);
    }
    void pass(std::span<const std::byte> input) {
        input_ = Text{reinterpret_cast<const char*>(input.data()), input.size()};
        pos_ = 0;
        used_ = {};
        valid(token() == "$MeshFormat");
        supported(token() == "4.1");
        auto binary = count();
        valid(binary <= 1);
        supported(binary == 0);
        auto width = count();
        supported(width == 4 || width == 8);
        mesh_.width_ = static_cast<int>(width);
        valid(token() == "$EndMeshFormat");
        bool have_nodes = false, have_elements = false;
        while (true) {
            skip();
            if (pos_ == input_.size())
                break;
            auto name = token();
            if (name == "$PhysicalNames") {
                names();
                valid(token() == "$EndPhysicalNames");
            } else if (name == "$Entities") {
                entities();
                valid(token() == "$EndEntities");
            } else if (name == "$Nodes") {
                blocks(true);
                have_nodes = true;
            } else if (name == "$Elements") {
                blocks(false);
                have_elements = true;
            } else {
                valid(name.starts_with('$') && !name.starts_with("$End") && name != "$MeshFormat");
                throw Code::Unsupported;
            }
        }
        valid(have_nodes && have_elements);
    }
    template <class List, class Key>
    void order(List& values, Key key) {
        std::sort(values.begin(), values.end(), [&](const auto& a, const auto& b) {
            step();
            return key(a) < key(b);
        });
        for (Size i = 1; i < values.size(); ++i) {
            step();
            valid(key(values[i - 1]) != key(values[i]));
        }
    }
    void resolve() {
        auto entity = [](const auto& e) { return e.key; };
        auto tag = [](const auto& e) { return e.tag; };
        order(mesh_.names_, entity);
        order(mesh_.entities_, entity);
        order(mesh_.nodes_, tag);
        order(mesh_.elements_, tag);
        for (auto block : blocks_) {
            issue_.byte = block.byte;
            find(mesh_.entities_, block.key, entity);
        }
        issue_.byte = input_.size();
        for (auto& e : mesh_.entities_) {
            for (int side : e.boundary) {
                find(mesh_.entities_, EntityTag{e.key.dimension - 1, side < 0 ? -side : side},
                     entity);
            }
        }
        for (auto& e : mesh_.elements_)
            for (Size i = 0; i < e.count; ++i)
                find(mesh_.nodes_, e.nodes[i], tag);
    }

public:
    Parser(MeshLimits limits, DocumentBudget& memory, std::stop_token stop, MeshIssue& issue,
           MeshOrigin origin)
        : Plan(memory, limits.work, stop), limits_(limits), issue_(issue), mesh_(origin) {}
    GmshMesh run(std::span<const std::byte> input) {
        admit(input.size() <= limits_.bytes);
        valid(!input.empty());
        pass(input);
        const auto block_count = mesh_.defined_ ? used_.blocks : 0;
        reserve(mesh_.raw_, input.size());
        reserve(mesh_.names_, used_.names);
        reserve(mesh_.entities_, used_.entities);
        reserve(mesh_.memberships_, used_.members);
        reserve(mesh_.nodes_, used_.nodes);
        reserve(mesh_.elements_, used_.elements);
        reserve(blocks_, block_count);
        step(input.size());
        mesh_.raw_.assign(input.begin(), input.end());
        mesh_.names_.reserve(used_.names);
        mesh_.entities_.reserve(used_.entities);
        mesh_.memberships_.reserve(used_.members);
        mesh_.nodes_.reserve(used_.nodes);
        mesh_.elements_.reserve(used_.elements);
        blocks_.reserve(block_count);
        store_ = true;
        pass(mesh_.raw_);
        resolve();
        step(0);
        return std::move(mesh_);
    }
};
} // namespace uvlas::io::gmsh_detail
namespace uvlas::io {
numeric::Result<GmshMesh> read_gmsh(const FieldCatalog& parent, const RootSnapshots& files,
                                    SourceId source, MeshLimits limits, DocumentBudget& budget,
                                    std::stop_token stop,
                                    std::optional<MeshIssue>& issue) noexcept {
    return gmsh_detail::guarded<GmshMesh>(source, issue, [&](MeshIssue& error) {
        auto bytes = files.lookup(parent, source, "gmsh-msh4.1-ascii");
        if (!bytes)
            throw bytes.error().code;
        for (auto ref : parent.files())
            if (ref.id.value == source.value) {
                error.node = ref.node;
                return gmsh_detail::Parser(limits, budget, stop, error,
                                           {*parent.identity(), source, ref.digest, ref.node})
                    .run(*bytes);
            }
        throw numeric::Code::InvalidInput;
    });
}
} // namespace uvlas::io
