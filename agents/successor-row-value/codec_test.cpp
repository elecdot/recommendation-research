#include "bank.hpp"
#include <set>
#include "cost.hpp"
#include <random>
int main() {
    std::mt19937 rng(4211);
    unsigned histories = 0;
    for (bool suppress : {false, true}) {
        for (unsigned n : {16u, 48u, 255u, 256u, 260u}) {
            Program p{{}, {}, !suppress, suppress};
            for (unsigned i = 0; i < (suppress ? 15u : 10u); ++i)
                p.fallback.push_back(1000000 + i * 77);
            Cost cost(p.fallback);
            for (unsigned i = 0; i < n; ++i) {
                Id src = i < 8 ? p.fallback[i] : 500000 + i;
                Slate v{src, 600000 + i, p.fallback[i % p.fallback.size()]};
                Row r{src, v, true};
                unsigned before = cost.bytes();
                unsigned delta = cost.marginal(r, 0, v.size());
                if (cost.bytes() != before)
                    throw std::runtime_error("probe mutates state");
                cost.add(r);
                p.rows.push_back(r);
                auto wire = encode_program(p);
                if (cost.bytes() != wire.size() || delta != std::max(1u, cost.bytes() - before))
                    throw std::runtime_error("incremental cost");
                auto q = decode_program(wire);
                if (q.fallback != p.fallback || q.rows.size() != p.rows.size())
                    throw std::runtime_error("wrong counts");
                for (unsigned j = 0; j < 3; ++j) {
                    auto origin = p.rows[rng() % p.rows.size()];
                    auto it = std::find_if(q.rows.begin(), q.rows.end(),
                                           [&](const Row &s) { return s.source == origin.source; });
                    if (it == q.rows.end() || it->targets != origin.targets)
                        throw std::runtime_error("lost wire ID");
                }
            }
        }
        Slate inventory;
        for (Id id = 1; id <= 32; ++id)
            inventory.push_back(id);
        Slate fallback(inventory.begin(), inventory.begin() + (suppress ? 15 : 10));
        for (unsigned i = 0; i < 1000; ++i) {
            auto ids = inventory;
            std::shuffle(ids.begin(), ids.end(), rng);
            ids.resize(rng() % 9);
            if (i % 4 == 0)
                ids.assign(inventory.begin(), inventory.begin() + rng() % 9);
            auto canonical_row = canonical(ids, fallback);
            for (unsigned j = 0; j < 20; ++j) {
                Id h[5];
                for (auto &v : h)
                    v = 1 + rng() % 50;
                unsigned length = 1 + rng() % 5;
                if (rank(inventory, ids, h, length, !suppress, suppress, length > 1) !=
                    rank(fallback, canonical_row, h, length, !suppress, suppress, length > 1))
                    throw std::runtime_error("unsafe canonicalization");
                ++histories;
            }
        }
    }
    std::cout << "Checked codec, shared-byte accounting and " << histories << " history/slate pairs.\n";
}
