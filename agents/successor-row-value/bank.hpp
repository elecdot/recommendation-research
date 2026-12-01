#pragma once
// Compile a chronological slate and its candidate successor rows before replaying the session.
#include "../on-device-candidate-budget/cloud.hpp"
#include "codec.hpp"
#include <map>

using namespace rv;
constexpr unsigned NF = 18;
constexpr unsigned NB = 8;
constexpr std::array<unsigned, NB> caps = {96, 128, 192, 256, 384, 512, 768, 1024};

template <class T> void write_one(std::ostream &f, T value) {
    f.write(reinterpret_cast<const char *>(&value), sizeof(T));
}
template <class T> void write_vec(std::ostream &f, const std::vector<T> &v) {
    write_one(f, uint32_t(v.size()));
    f.write(reinterpret_cast<const char *>(v.data()), v.size() * sizeof(T));
}
template <class T> T read_one(std::istream &f) {
    T v{};
    f.read(reinterpret_cast<char *>(&v), sizeof(T));
    if (!f)
        throw std::runtime_error("short input");
    return v;
}
template <class T> std::vector<T> read_vec(std::istream &f) {
    std::vector<T> v(read_one<uint32_t>(f));
    f.read(reinterpret_cast<char *>(v.data()), v.size() * sizeof(T));
    if (!f)
        throw std::runtime_error("short vector");
    return v;
}
struct Design {
    Id anchor;
    Bytes legacy;
    std::vector<Bytes> smaller;
    Program p;
};
void save(std::ostream &f, const Design &g) {
    write_one(f, g.anchor);
    write_vec(f, g.legacy);
    for (auto &b : g.smaller)
        write_vec(f, b);
    write_vec(f, g.p.fallback);
    write_one(f, uint32_t(g.p.rows.size()));
    for (auto &row : g.p.rows) {
        write_one(f, row.source);
        write_one(f, uint8_t(row.incumbent));
        write_vec(f, row.targets);
    }
}
Design restore(std::istream &f) {
    Design g;
    g.anchor = read_one<Id>(f);
    g.legacy = read_vec<uint8_t>(f);
    for (unsigned i = 0; i < NB; ++i)
        g.smaller.push_back(read_vec<uint8_t>(f));
    g.p.repeat = g.legacy[0] & 8;
    g.p.exclude = g.legacy[0] & 128;
    g.p.fallback = read_vec<Id>(f);
    unsigned n = read_one<unsigned>(f);
    while (n--) {
        Id s = read_one<Id>(f);
        bool old = read_one<uint8_t>(f);
        g.p.rows.push_back({s, read_vec<Id>(f), old});
    }
    return g;
}
inline unsigned rank_of(const Slate &s, Id y) {
    auto it = std::find(s.begin(), s.end(), y);
    return it == s.end() ? 0 : 1 + unsigned(it - s.begin());
}
inline double dcg(unsigned r) {
    static const double d[] = {0,
                               1,
                               .6309297535714575,
                               .5,
                               .4306765580733931,
                               .3868528072345416,
                               .3562071871080222,
                               .3333333333333333,
                               .3154648767857288,
                               .3010299956639812,
                               .2890648263178879};
    return d[r];
}
using Four = std::array<uint32_t, 4>;
using Feat = std::array<float, NF>;
using Label = std::array<double, 6>;
struct Aux {
    Edges next, reach;
    std::vector<float> nextsum, reachsum, anchors;
    double typical;
    Aux(fs::path d)
        : next(d, "next"), reach(d, "reach"), nextsum(load<float>(d / "next_sum.bin")),
          reachsum(load<float>(d / "reach_sum.bin")), anchors(load<float>(d / "anchors.bin")) {
        typical = std::accumulate(reachsum.begin(), reachsum.end(), 0.) /
                  std::accumulate(anchors.begin(), anchors.end(), 0.);
    }
};
inline double lookup(const Edges &e, int i, int j) {
    if (i < 0 || j < 0)
        return 0;
    for (int p = e.ptr[i]; p < e.ptr[i + 1]; ++p)
        if (e.dest[p] == j)
            return e.val[p];
    return 0;
}
