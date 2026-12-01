#include "bank.hpp"
struct Historical {
    uint32_t id[6], length;
    float weight;
};
static_assert(sizeof(Historical) == 32);
int main(int argc, char **argv) {
    if (argc != 3)
        throw std::runtime_error("usage: context BANK HISTORY");
    fs::path dir = argv[1];
    auto old = load<Historical>(argv[2]);
    std::ifstream bank(dir / "bank.bin", std::ios::binary);
    unsigned groups = read_one<uint32_t>(bank);
    std::ofstream out(dir / "context.bin", std::ios::binary);
    for (unsigned g = 0; g < groups; ++g) {
        auto design = restore(bank);
        std::unordered_map<Id, unsigned> lookup;
        for (unsigned i = 0; i < design.p.rows.size(); ++i)
            lookup[design.p.rows[i].source] = i;
        using Values = std::array<float, 25>;
        std::vector<Values> totals(design.p.rows.size());
        auto it = std::lower_bound(old.begin(), old.end(), design.anchor,
                                   [](const auto &r, Id a) { return r.id[0] < a; });
        for (; it != old.end() && it->id[0] == design.anchor; ++it) {
            for (unsigned t = 2; t < it->length; ++t) {
                auto found = lookup.find(it->id[t - 1]);
                if (found == lookup.end())
                    continue;
                auto &v = totals[found->second];
                const auto &r = design.p.rows[found->second];
                Id y = it->id[t];
                float w = it->weight;
                v[0] += w;
                auto base = rank_of(
                    rank(design.p.fallback, {}, it->id, t, design.p.repeat, design.p.exclude), y);
                Slate prefix;
                bool matched = false;
                for (unsigned j = 0; j < r.targets.size(); ++j) {
                    prefix.push_back(r.targets[j]);
                    matched |= r.targets[j] == y;
                    unsigned pr = rank_of(
                        rank(design.p.fallback, prefix, it->id, t, design.p.repeat, design.p.exclude),
                        y);
                    v[1 + 3 * j] += w * ((pr > 0) - (base > 0));
                    v[2 + 3 * j] += w * (dcg(pr) - dcg(base));
                    v[3 + 3 * j] += w * matched;
                }
            }
        }
        out.write(reinterpret_cast<const char *>(totals.data()), totals.size() * sizeof(Values));
    }
    return out ? 0 : 1;
}
