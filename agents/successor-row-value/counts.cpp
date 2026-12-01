#include <algorithm>
#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
struct Pair {
    uint32_t source, dest;
    float weight;
    uint32_t kind;
};
static_assert(sizeof(Pair) == 16);
struct Target {
    int32_t dest;
    float weight;
};

template <class T> void put(std::ofstream &o, const T &value) {
    o.write(reinterpret_cast<const char *>(&value), sizeof(T));
}
struct Output {
    std::ofstream ptr, indices, weights, sums;
    int32_t count = 0;
    explicit Output(const fs::path &dir, const std::string &name)
        : ptr(dir / (name + "_ptr.bin"), std::ios::binary),
          indices(dir / (name + "_ix.bin"), std::ios::binary),
          weights(dir / (name + "_val.bin"), std::ios::binary),
          sums(dir / (name + "_sum.bin"), std::ios::binary) {
        put(ptr, count);
    }
    void row(std::vector<Target> &v, int keep, const std::vector<float> &pop) {
        double sum = 0;
        for (auto t : v)
            sum += t.weight;
        const size_t k = std::min<size_t>(v.size(), keep);
        std::partial_sort(v.begin(), v.begin() + k, v.end(), [&](auto a, auto b) {
            if (a.weight != b.weight)
                return a.weight > b.weight;
            if (pop[a.dest] != pop[b.dest])
                return pop[a.dest] > pop[b.dest];
            return a.dest < b.dest;
        });
        for (size_t i = 0; i < k; ++i) {
            put(indices, v[i].dest);
            put(weights, v[i].weight);
        }
        count += k;
        put(ptr, count);
        put(sums, float(sum));
        v.clear();
    }
};
int main(int argc, char **argv) {
    if (argc != 6)
        throw std::runtime_error("usage: counts buckets dest n width full");
    fs::path tmp = argv[1], out = argv[2];
    size_t n = std::stoul(argv[3]), width = std::stoul(argv[4]);
    bool full = std::stoi(argv[5]);
    std::vector<float> pop(n);
    std::ifstream pf(out / "pop.bin", std::ios::binary);
    pf.read(reinterpret_cast<char *>(pop.data()), n * 4);
    if (!pf)
        throw std::runtime_error("missing popularity");
    std::vector<Output> outputs;
    for (auto tag : {"next", "reach", "direct", "shared"}) {
        if (outputs.size() >= 2 && !full)
            break;
        outputs.emplace_back(out, tag);
    }
    for (size_t lo = 0; lo < n; lo += width) {
        std::ifstream f(tmp / std::to_string(lo / width), std::ios::binary | std::ios::ate);
        std::vector<Pair> pairs;
        if (f) {
            size_t bytes = f.tellg();
            if (bytes % 16)
                throw std::runtime_error("partial record");
            pairs.resize(bytes / 16);
            f.seekg(0);
            f.read(reinterpret_cast<char *>(pairs.data()), bytes);
        }
        std::sort(pairs.begin(), pairs.end(), [](const Pair &a, const Pair &b) {
            return a.source != b.source ? a.source < b.source : a.dest < b.dest;
        });
        std::array<std::vector<Target>, 4> rows;
        size_t pos = 0;
        for (size_t src = lo; src < std::min(n, lo + width); ++src) {
            while (pos < pairs.size() && pairs[pos].source == src) {
                uint32_t dest = pairs[pos].dest;
                std::array<double, 4> sums{};
                do {
                    auto [s, j, w, k] = pairs[pos++];
                    if (k == 0)
                        sums[1] += w;
                    else if (k <= 4) {
                        if (k == 1)
                            sums[0] += w;
                        sums[2] += w / k;
                        sums[3] += w / k;
                    } else
                        sums[3] += w / (k - 4);
                } while (pos < pairs.size() && pairs[pos].source == src && pairs[pos].dest == dest);
                for (size_t z = 0; z < outputs.size(); ++z)
                    if (sums[z] > 0)
                        rows[z].push_back({int32_t(dest), float(sums[z])});
            }
            for (size_t z = 0; z < outputs.size(); ++z)
                outputs[z].row(rows[z], z < 2 ? 256 : 512, pop);
        }
        if (pos != pairs.size())
            throw std::runtime_error("source outside bucket");
    }
    for (auto &o : outputs)
        if (!o.ptr || !o.indices || !o.weights || !o.sums)
            throw std::runtime_error("write failure");
}
