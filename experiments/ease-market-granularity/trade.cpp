// A Curveball step draws two distinct active rows, then uniformly partitions
// their exclusive columns. The row lengths and each column degree are invariant.
#include <algorithm>
#include <cstdint>
#include <random>
#include <vector>

namespace {
using Engine = std::mt19937_64;

uint64_t draw(Engine& generator, uint64_t n) {
    const uint64_t skip = -n % n;
    uint64_t value;
    do {
        value = generator();
    } while (value < skip);
    return value % n;
}
}

extern "C" int64_t trade(int rows, const int* offsets, int* items, uint64_t seed,
                         int64_t steps) {
    if (rows < 2) return 0;
    Engine generator(seed);
    int64_t changed = 0;
    std::vector<int> common, pool;
    for (int64_t step = 0; step < steps; ++step) {
        const int a = draw(generator, rows);
        int b = draw(generator, rows - 1);
        if (b >= a) ++b;
        int* left = items + offsets[a];
        int* right = items + offsets[b];
        const int na = offsets[a + 1] - offsets[a];
        const int nb = offsets[b + 1] - offsets[b];
        pool.clear();
        common.clear();
        int i = 0, j = 0;
        while (i < na && j < nb) {
            if (left[i] < right[j]) pool.push_back(left[i++]);
            else if (left[i] > right[j]) pool.push_back(right[j++]);
            else {
                common.push_back(left[i++]);
                ++j;
            }
        }
        pool.insert(pool.end(), left + i, left + na);
        pool.insert(pool.end(), right + j, right + nb);
        const int take = na - static_cast<int>(common.size());
        const int total = static_cast<int>(pool.size());
        if (!take || take == total) continue;
        for (int k = 0; k < take; ++k) {
            std::swap(pool[k], pool[k + draw(generator, total - k)]);
        }
        std::sort(pool.begin(), pool.begin() + take);
        std::sort(pool.begin() + take, pool.end());
        // If the row changes, at least one selected exclusive item was not in it.
        if (!std::includes(left, left + na, pool.begin(), pool.begin() + take)) {
            ++changed;
            std::merge(pool.begin(), pool.begin() + take, common.begin(), common.end(), left);
            std::merge(pool.begin() + take, pool.end(), common.begin(), common.end(), right);
        }
    }
    return changed;
}
