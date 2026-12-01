#include "bank.hpp"
int main(int argc, char **argv) {
    if (argc != 3)
        throw std::runtime_error("usage: oracle BANK QUERIES");
    fs::path dir = argv[1];
    auto q = load<uint64_t>(argv[2]);
    auto group = load<uint32_t>(dir / "groups.bin");
    std::ifstream f(dir / "bank.bin", std::ios::binary);
    unsigned ng = read_one<uint32_t>(f);
    std::vector<std::vector<unsigned>> slots(ng);
    for (unsigned i = 0; i < group.size(); ++i)
        slots[group[i]].push_back(i);
    std::vector<std::array<unsigned, 6>> out(group.size());
    for (unsigned i = 0; i < ng; ++i) {
        auto g = restore(f);
        std::unordered_map<Id, Row *> ref;
        for (auto &r : g.p.rows)
            if (r.incumbent)
                ref[r.source] = &r;
        std::unordered_set<Id> common;
        auto encode = [&](const std::unordered_set<Id> &src) {
            Program p{g.p.fallback, {}, g.p.repeat, g.p.exclude};
            for (auto &r : g.p.rows)
                if (r.incumbent && src.contains(r.source))
                    p.rows.push_back(r);
            return std::min(g.legacy.size(), encode_program(p).size());
        };
        for (unsigned s : slots[i]) {
            auto *rec = q.data() + 15 * s;
            Id h[6];
            std::copy_n(rec + 3, 6, h);
            std::unordered_set<Id> activated, needed;
            for (unsigned t = 2; t < rec[2]; ++t) {
                auto it = ref.find(h[t - 1]);
                if (it == ref.end())
                    continue;
                activated.insert(h[t - 1]);
                if (rank(g.p.fallback, it->second->targets, h, t, g.p.repeat, g.p.exclude) !=
                    rank(g.p.fallback, {}, h, t, g.p.repeat, g.p.exclude))
                    needed.insert(h[t - 1]);
            }
            common.insert(needed.begin(), needed.end());
            out[s] = {unsigned(encode(activated)), unsigned(encode(needed)),  0, unsigned(needed.size()),
                      unsigned(slots[i].size()),   unsigned(activated.size())};
        }
        unsigned shared = encode(common);
        for (unsigned s : slots[i])
            out[s][2] = shared;
    }
    std::ofstream o(dir / "oracle.bin", std::ios::binary);
    o.write(reinterpret_cast<const char *>(out.data()), out.size() * sizeof(out[0]));
    return o ? 0 : 1;
}
