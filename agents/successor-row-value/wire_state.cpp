// Decode the captured packets without a model, and account for what changed from the incumbent.
#include "bank.hpp"
int main(int argc, char **argv) {
    if (argc != 5)
        throw std::runtime_error("usage: wire_state BANK QUERIES TRIAL INDICES");
    fs::path bankdir = argv[1], out = argv[3];
    auto q = load<uint64_t>(argv[2]);
    auto features = load<float>(bankdir / "features.bin"),
         levels = load<float>(bankdir / "level-features.bin");
    std::ifstream names(out / "policies.tsv");
    std::string line;
    unsigned np = 0;
    while (std::getline(names, line))
        ++np;
    std::ifstream which(argv[4]);
    std::vector<unsigned> want;
    unsigned a;
    while (which >> a)
        want.push_back(a);
    std::vector<int> mapping(np, -1);
    for (unsigned i = 0; i < want.size(); ++i)
        mapping.at(want[i]) = i;
    std::ifstream bank(bankdir / "bank.bin", std::ios::binary),
        packets(out / "packets.bin", std::ios::binary);
    unsigned ng = read_one<uint32_t>(bank);
    auto group = load<uint32_t>(bankdir / "groups.bin");
    std::vector<std::vector<unsigned>> slots(ng);
    for (unsigned i = 0; i < group.size(); ++i)
        slots[group[i]].push_back(i);
    auto meta = load<Four>(bankdir / "events.bin");
    size_t ns = q.size() / 15;
    std::vector<std::vector<std::array<float, 5>>> risk(want.size(),
                                                        std::vector<std::array<float, 5>>(ng));
    std::vector<std::vector<std::array<uint8_t, 3>>> flips(want.size(),
                                                           std::vector<std::array<uint8_t, 3>>(ns * 5));
    unsigned first = 0;
    for (unsigned g = 0; g < ng; ++g) {
        auto design = restore(bank);
        for (unsigned p = 0; p < np; ++p) {
            auto wire = read_vec<uint8_t>(packets);
            int k = mapping[p];
            if (k < 0)
                continue;
            Program decoded;
            bool legacy = wire[0] & 64;
            if (legacy) {
                decoded = design.p;
                decoded.rows.clear();
                for (const auto &r : design.p.rows)
                    if (r.incumbent)
                        decoded.rows.push_back(r);
            } else
                decoded = decode_program(wire);
            std::unordered_map<Id, const Slate *> by;
            std::unordered_map<Id, const Row *> all;
            for (const auto &r : decoded.rows)
                by[r.source] = &r.targets;
            auto &res = risk[k][g];
            res = {0, 0, 0, 0, 0};
            for (unsigned j = 0; j < design.p.rows.size(); ++j) {
                const auto &r = design.p.rows[j];
                all[r.source] = &r;
                auto it = by.find(r.source);
                unsigned before = r.incumbent ? r.targets.size() : 0,
                         after = it == by.end() ? 0 : it->second->size();
                bool supported =
                    after <= r.targets.size() &&
                    (!after || std::equal(it->second->begin(), it->second->end(), r.targets.begin()));
                if (!supported) {
                    res[4]++;
                    continue;
                }
                if (after == before)
                    continue;
                auto x = features.data() + size_t(first + j) * NF;
                auto v = levels.data() + size_t(first + j) * 32;
                res[0] += x[0];
                res[3] += 1;
                for (unsigned c = 0; c < 2; ++c)
                    res[1 + c] += x[0] * ((before ? v[(before - 1) * 4 + c] : 0) -
                                          (after ? v[(after - 1) * 4 + c] : 0));
            }
            for (const auto &r : decoded.rows)
                if (!all.contains(r.source))
                    res[4]++;
            for (unsigned s : slots[g]) {
                const auto *rec = q.data() + 15 * s;
                Id h[6];
                std::copy_n(rec + 3, 6, h);
                for (unsigned t = 2; t < rec[2]; ++t) {
                    const auto source = h[t - 1];
                    auto ri = all.find(source);
                    auto ci = by.find(source);
                    static const Slate empty;
                    const Slate &ref =
                        ri != all.end() && ri->second->incumbent ? ri->second->targets : empty;
                    const Slate &candidate = ci != by.end() ? *ci->second : empty;
                    auto x = rank(design.p.fallback, ref, h, t, design.p.repeat, design.p.exclude);
                    auto y = rank(decoded.fallback, candidate, h, t, decoded.repeat, decoded.exclude);
                    size_t at = size_t(s) * 5 + t - 1;
                    if (rank_of(x, h[t]) != meta[at][1])
                        throw std::runtime_error("reference mismatch");
                    uint8_t state = ref == candidate ? 0 : candidate.empty() ? 1 : ref.empty() ? 2 : 3;
                    flips[k][at] = {state, uint8_t(x != y), uint8_t(rank_of(y, h[t]))};
                }
            }
        }
        first += design.p.rows.size();
    }
    auto tag = fs::path(argv[4]).stem().string();
    std::ofstream r(out / ("risk-" + tag + ".bin"), std::ios::binary),
        f(out / ("changes-" + tag + ".bin"), std::ios::binary);
    for (unsigned k = 0; k < want.size(); ++k) {
        r.write(reinterpret_cast<char *>(risk[k].data()), risk[k].size() * sizeof(risk[k][0]));
        f.write(reinterpret_cast<char *>(flips[k].data()), flips[k].size() * sizeof(flips[k][0]));
    }
}
