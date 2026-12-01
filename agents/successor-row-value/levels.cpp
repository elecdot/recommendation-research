// Historical marginal utility of each row prefix and its fixed-inventory replay outcome.
#include "bank.hpp"

int main(int argc, char **argv) {
    if (argc != 6)
        throw std::runtime_error("usage: levels model aux queries bank server");
    Model m(argv[1], argv[5], false, false);
    Edges next(argv[2], "next");
    auto sum = load<float>(fs::path(argv[2]) / "next_sum.bin");
    auto q = load<uint64_t>(argv[3]);
    size_t n = q.size() / 15;
    fs::path dir = argv[4];
    std::ifstream f(dir / "bank.bin", std::ios::binary);
    unsigned ng = read_one<uint32_t>(f);
    auto groups = load<uint32_t>(dir / "groups.bin");
    auto events = load<Four>(dir / "events.bin");
    std::vector<std::vector<unsigned>> slots(ng);
    for (unsigned i = 0; i < n; ++i)
        slots[groups[i]].push_back(i);
    std::ofstream features(dir / "level-features.bin", std::ios::binary);
    std::vector<uint8_t> actual(n * 5 * 8, 0);
    unsigned first = 0;
    for (unsigned index = 0; index < ng; ++index) {
        auto g = restore(f);
        std::unordered_map<Id, unsigned> source;
        for (unsigned ri = 0; ri < g.p.rows.size(); ++ri) {
            const auto &r = g.p.rows[ri];
            source[r.source] = ri;
            int code = m.code.at(r.source);
            std::unordered_map<Id, double> probabilities;
            auto fill = [&](Id id) {
                if (probabilities.contains(id))
                    return;
                auto it = m.code.find(id);
                double p = it == m.code.end()
                               ? 0.
                               : (lookup(next, code, it->second) + 5. * m.pop[it->second] / m.total) /
                                     (sum[code] + 5.);
                probabilities[id] = p;
            };
            fill(g.anchor);
            fill(r.source);
            for (Id j : g.p.fallback)
                fill(j);
            for (Id j : r.targets)
                fill(j);
            Id h[] = {g.anchor, r.source};
            auto fallback = rank(g.p.fallback, {}, h, 2, g.p.repeat, g.p.exclude);
            double bh = 0, bd = 0;
            for (unsigned k = 0; k < fallback.size(); ++k) {
                bh += probabilities[fallback[k]];
                bd += dcg(k + 1) * probabilities[fallback[k]];
            }
            std::array<std::array<float, 4>, 8> level{};
            Slate segment;
            double mass = 0;
            for (unsigned k = 0; k < r.targets.size(); ++k) {
                segment.push_back(r.targets[k]);
                mass += probabilities[r.targets[k]];
                auto top = rank(g.p.fallback, segment, h, 2, g.p.repeat, g.p.exclude);
                double sh = -bh, sd = -bd, turn = 0;
                for (unsigned j = 0; j < top.size(); ++j) {
                    double p = probabilities[top[j]];
                    sh += p;
                    sd += dcg(j + 1) * p;
                    unsigned before = rank_of(fallback, top[j]);
                    turn += (!before) * .1 + .25 * std::abs(dcg(j + 1) - dcg(before));
                }
                level[k] = {float(sh), float(sd), float(mass), float(turn)};
            }
            features.write(reinterpret_cast<char *>(level.data()), sizeof(level));
        }
        for (unsigned slot : slots[index]) {
            auto *rec = q.data() + 15 * slot;
            Id h[6];
            std::copy_n(rec + 3, 6, h);
            for (unsigned t = 2; t < rec[2]; ++t) {
                auto it = source.find(h[t - 1]);
                if (it == source.end())
                    continue;
                const auto &r = g.p.rows[it->second];
                Slate segment;
                unsigned at = slot * 5 + t - 1;
                if (events[at][3] != first + it->second + 1)
                    throw std::runtime_error("row identity mismatch");
                for (unsigned l = 0; l < r.targets.size(); ++l) {
                    segment.push_back(r.targets[l]);
                    auto top = rank(g.p.fallback, segment, h, t, g.p.repeat, g.p.exclude);
                    actual[at * 8 + l] = rank_of(top, h[t]);
                }
                if (actual[at * 8 + r.targets.size() - 1] != events[at][2])
                    throw std::runtime_error("complete row mismatch");
            }
        }
        first += g.p.rows.size();
    }
    std::ofstream out(dir / "level-ranks.bin", std::ios::binary);
    out.write(reinterpret_cast<char *>(actual.data()), actual.size());
    if (!out || !features)
        throw std::runtime_error("level write failed");
}
