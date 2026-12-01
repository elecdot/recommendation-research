// Simple history-only slates with the phase-I first response and no per-item relations.
#include "bank.hpp"
int main(int argc, char **argv) {
    if (argc != 4)
        throw std::runtime_error("usage: alternatives BANK QUERIES OUTPUT");
    fs::path dir = argv[1], outdir = argv[3];
    fs::create_directories(outdir);
    std::ifstream bank(dir / "bank.bin", std::ios::binary);
    unsigned ng = read_one<uint32_t>(bank);
    auto q = load<uint64_t>(argv[2]);
    auto groups = load<uint32_t>(dir / "groups.bin");
    size_t ns = groups.size();
    std::vector<std::vector<unsigned>> slots(ng);
    for (unsigned s = 0; s < ns; ++s)
        slots[groups[s]].push_back(s);
    constexpr unsigned policies = 9;
    std::vector<uint8_t> ranks(policies * ns * 5);
    std::vector<uint16_t> sizes(policies * ng);
    for (unsigned j = 0; j < ng; ++j) {
        Design g = restore(bank);
        Packet ref(g.legacy);
        for (unsigned p = 0; p < policies; ++p) {
            bool suppress = p == 8;
            Program cfg{{}, {}, false, g.p.exclude};
            unsigned len = std::min<size_t>(ref.inventory.size(), (suppress || g.p.exclude) ? 15 : 10);
            cfg.fallback.assign(ref.inventory.begin(), ref.inventory.begin() + len);
            auto bytes = encode_program(cfg);
            bytes[6] |= uint8_t(p << 1);
            sizes[p * ng + j] = bytes.size();
            unsigned policy = bytes[6] >> 1;
            bytes[6] &= 1;
            auto decoded = decode_program(bytes);
            for (unsigned s : slots[j]) {
                const auto *rec = q.data() + 15 * s;
                Id h[6];
                std::copy_n(rec + 3, 6, h);
                for (unsigned t = 1; t < rec[2]; ++t) {
                    Slate top;
                    if (t == 1)
                        top = rank(decoded.fallback, {}, h, t, false, decoded.exclude, false);
                    else if (policy == 8)
                        top = rank(decoded.fallback, {}, h, t, false, true, false);
                    else {
                        unsigned keep = (policy <= 2 ? 0 : (policy <= 4 ? 2 : 5));
                        if (policy == 0 || policy == 7)
                            keep = 0;
                        auto offer = [&](Id id) {
                            if (top.size() < 10 && std::find(top.begin(), top.end(), id) == top.end())
                                top.push_back(id);
                        };
                        for (unsigned i = 0; i < keep; ++i)
                            offer(decoded.fallback[i]);
                        if (policy >= 1 && policy <= 6) {
                            int count = policy % 2 ? 1 : 5;
                            for (int i = t - 1; i >= 0 && int(t) - i <= count; --i)
                                offer(h[i]);
                        }
                        if (policy == 7) {
                            std::map<Id, std::pair<int, int>> frequ;
                            for (unsigned i = 0; i < t; ++i) {
                                frequ[h[i]].first++;
                                frequ[h[i]].second = i;
                            }
                            std::vector<std::tuple<int, int, Id>> priority;
                            for (auto &[id, sc] : frequ)
                                priority.emplace_back(-sc.first, -sc.second, id);
                            std::sort(priority.begin(), priority.end());
                            for (auto v : priority)
                                offer(std::get<2>(v));
                        }
                        for (auto id : decoded.fallback)
                            offer(id);
                    }
                    ranks[(p * ns + s) * 5 + t - 1] = rank_of(top, h[t]);
                }
            }
        }
    }
    std::ofstream r(outdir / "ranks.bin", std::ios::binary), s(outdir / "bytes.bin", std::ios::binary);
    r.write(reinterpret_cast<char *>(ranks.data()), ranks.size());
    s.write(reinterpret_cast<char *>(sizes.data()), sizes.size() * 2);
    if (!r || !s)
        throw std::runtime_error("output failure");
}
