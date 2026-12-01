#pragma once
#include <queue>
unsigned varsize(uint32_t d) {
    return d < 128 ? 1 : d < 16384 ? 2 : d < 2097152 ? 3 : d < 268435456 ? 4 : 5;
}
struct Cost {
    std::set<Id> ids;
    std::unordered_map<Id, unsigned> initial;
    unsigned f = 0, gaps = 0, edges = 0, nrows = 0, outside = 0, maxkey = 0;
    explicit Cost(const Slate &fallback) : f(fallback.size()) {
        for (unsigned i = 0; i < f; ++i) {
            initial[fallback[i]] = i;
            insert(fallback[i]);
        }
    }
    void insert(Id id) {
        auto [it, new_id] = ids.insert(id);
        if (!new_id)
            return;
        Id prev = it == ids.begin() ? 0 : *std::prev(it);
        auto next = std::next(it);
        if (next != ids.end())
            gaps += varsize(*next - id) - varsize(*next - prev);
        gaps += varsize(id - prev);
    }
    void extend(const Row &r, unsigned before, unsigned after) {
        if (!before) {
            ++nrows;
            auto it = initial.find(r.source);
            if (it != initial.end())
                maxkey = std::max(maxkey, it->second + 1);
            else
                maxkey = f + (++outside);
            insert(r.source);
        }
        edges += after - before;
        for (unsigned i = before; i < after; ++i)
            insert(r.targets[i]);
    }
    void add(const Row &r) { extend(r, 0, r.targets.size()); }
    unsigned marginal(const Row &r, unsigned before, unsigned after) {
        std::array<unsigned, 5> saved = {gaps, edges, nrows, outside, maxkey};
        std::array<Id, 9> added{};
        unsigned n = 0;
        if (!before && !ids.contains(r.source))
            added[n++] = r.source;
        for (unsigned i = before; i < after; ++i)
            if (!ids.contains(r.targets[i]) &&
                std::find(added.begin(), added.begin() + n, r.targets[i]) == added.begin() + n)
                added[n++] = r.targets[i];
        auto old = bytes();
        extend(r, before, after);
        auto current = bytes();
        for (unsigned i = 0; i < n; ++i)
            ids.erase(added[i]);
        std::tie(gaps, edges, nrows, outside, maxkey) =
            std::tuple{saved[0], saved[1], saved[2], saved[3], saved[4]};
        return std::max(1u, current - old);
    }
    unsigned bytes() const {
        unsigned d = ids.size(), w = d <= 256 ? 1 : 2;
        return 8 + std::min({4 * f + 5 * nrows + 4 * edges, 4 * d + (1 + w) * nrows + w * edges,
                             4 * d + maxkey + w * edges, gaps + f * w + (1 + w) * nrows + w * edges});
    }
};
struct Prefix {
    std::vector<unsigned> order, length, wire;
    std::vector<double> total;
};
