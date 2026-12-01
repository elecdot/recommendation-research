// History overlay on both sides. The same reference packet is issued at a session's first click.
#include "bank.hpp"
int main(int argc, char **argv) {
    if (argc != 5)
        throw std::runtime_error("usage: cross BANK TRIAL QUERY OUTPUT");
    fs::path dir = argv[1], run = argv[2], out = argv[4];
    auto q = load<uint64_t>(argv[3]);
    auto groups = load<uint32_t>(dir / "groups.bin");
    std::ifstream pf(run / "packets.bin", std::ios::binary), c(run / "policies.tsv");
    unsigned np = 0;
    std::string line;
    while (std::getline(c, line))
        ++np;
    unsigned ng = *std::max_element(groups.begin(), groups.end()) + 1;
    std::vector<std::vector<unsigned>> slots(ng);
    for (unsigned i = 0; i < groups.size(); ++i)
        slots[groups[i]].push_back(i);
    std::vector<uint8_t> out_r(size_t(np) * groups.size() * 5, 0);
    for (unsigned j = 0; j < ng; ++j) {
        for (unsigned k = 0; k < np; ++k) {
            auto bytes = read_vec<uint8_t>(pf);
            Program p;
            if (bytes[0] & 64) {
                bytes[0] |= 8 | 32;
                Packet legacy(bytes);
                if (legacy.exclude)
                    throw std::runtime_error("first-screen assumption");
                p.fallback = legacy.inventory;
                p.fallback.resize(std::min<size_t>(10, p.fallback.size()));
                for (unsigned i = 0; i < legacy.rows.size(); ++i)
                    if (!legacy.rows[i].empty())
                        p.rows.push_back({legacy.inventory[i], legacy.rows[i], true});
            } else {
                bytes[0] |= 8;
                p = decode_program(bytes);
                if (p.exclude)
                    throw std::runtime_error("first-screen assumption");
            }
            std::unordered_map<Id, const Slate *> index;
            for (const auto &r : p.rows)
                index[r.source] = &r.targets;
            for (unsigned s : slots[j]) {
                auto *rec = q.data() + 15 * s;
                Id h[6];
                std::copy_n(rec + 3, 6, h);
                for (unsigned t = 1; t < rec[2]; ++t) {
                    static const Slate empty;
                    auto it = index.find(h[t - 1]);
                    auto top = rank(p.fallback, it == index.end() ? empty : *it->second, h, t, true,
                                    false, t > 1);
                    out_r[(size_t(k) * groups.size() + s) * 5 + t - 1] = rank_of(top, h[t]);
                }
            }
        }
    }
    std::ofstream dst(out, std::ios::binary);
    dst.write(reinterpret_cast<char *>(out_r.data()), out_r.size());
    return dst ? 0 : 1;
}
