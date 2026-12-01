#include "bank.hpp"
int main(int argc, char **argv) {
    if (argc != 6)
        throw std::runtime_error("usage: reference model queries specs server outfile");
    Model m(argv[1], argv[4], false, false);
    auto q = load<uint64_t>(argv[2]);
    auto cs = configs(argv[3]);
    std::map<Id, std::vector<unsigned>> slots;
    for (unsigned i = 0; i < q.size() / 15; ++i)
        slots[q[i * 15 + 3]].push_back(i);
    std::vector<std::array<double, 5>> scores(cs.size());
    for (auto &[a, idx] : slots) {
        auto order = m.server(a, 512);
        for (unsigned i = 0; i < cs.size(); ++i) {
            auto wire = encode(m, order, a, cs[i]);
            Packet packet(wire);
            scores[i][3] += wire.size() * idx.size();
            scores[i][4] += idx.size();
            for (unsigned s : idx) {
                auto r = q.data() + 15 * s;
                Id h[6];
                std::copy_n(r + 3, 6, h);
                for (unsigned t = 2; t < r[2]; ++t) {
                    bool on = false;
                    auto list = packet.rank(h, t, on);
                    auto rank = rank_of(list, h[t]);
                    scores[i][0]++;
                    scores[i][1] += rank > 0;
                    scores[i][2] += dcg(rank);
                }
            }
        }
    }
    std::ofstream f(argv[5]);
    f.precision(12);
    for (unsigned i = 0; i < cs.size(); ++i) {
        f << cs[i].name;
        for (double v : scores[i])
            f << " " << v;
        f << "\n";
    }
}
