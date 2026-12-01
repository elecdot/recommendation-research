// Rank source rows before refresh, serialize the selected subset, and verify its client replay.
#include "bank.hpp"
#include <set>
#include <tuple>

struct Option {
    std::string name, mode;
    int col, scope; // 0 incumbent effective rows; 1 expanded candidates
    unsigned cap;
    double parameter;
    bool per_byte;
};

#include "cost.hpp"
#include "marginals.hpp"
Prefix make_order(const Design &g, const float *score, unsigned stride, const Option &o) {
    Prefix p;
    for (unsigned i = 0; i < g.p.rows.size(); ++i)
        if (o.scope || g.p.rows[i].incumbent)
            p.order.push_back(i);
    auto priority = [&](unsigned i) {
        float value = score[i * stride + o.col];
        return o.per_byte ? value / std::max(1.f, score[i * stride + stride - 1]) : value;
    };
    std::sort(p.order.begin(), p.order.end(), [&](unsigned a, unsigned b) {
        auto x = priority(a), y = priority(b);
        return x == y ? a < b : x > y;
    });
    Cost cost(g.p.fallback);
    p.wire.push_back(cost.bytes());
    p.total.push_back(0);
    for (unsigned i : p.order) {
        p.length.push_back(g.p.rows[i].targets.size());
        cost.add(g.p.rows[i]);
        p.wire.push_back(cost.bytes());
        p.total.push_back(p.total.back() + std::max(0.f, score[i * stride + o.col]));
    }
    if (!std::is_sorted(p.wire.begin(), p.wire.end()))
        throw std::runtime_error("nonmonotone prefix cost");
    return p;
}

int main(int argc, char **argv) {
    if (argc >= 4 && std::string(argv[1]) == "--decode") {
        auto bytes = load<uint8_t>(argv[2]);
        Slate h, top;
        for (int i = 3; i < argc; ++i)
            h.push_back(std::stoul(argv[i]));
        if (h.size() > 5 || bytes.empty())
            throw std::runtime_error("invalid input");
        if (bytes[0] & 64) {
            Packet p(bytes);
            bool active = false;
            top = p.rank(h.data(), h.size(), active);
        } else {
            auto p = decode_program(bytes);
            Slate row;
            for (const auto &r : p.rows)
                if (r.source == h.back())
                    row = r.targets;
            top = rank(p.fallback, row, h.data(), h.size(), p.repeat, p.exclude, h.size() > 1);
        }
        for (Id id : top)
            std::cout << id << " ";
        std::cout << "\n";
        return 0;
    }
    if (argc != 8 && argc != 11)
        throw std::runtime_error(
            "usage: pack BANK QUERY SCORES NCOL OPTIONS OUT verify [MODEL CONFIG SERVER]");
    fs::path dir = argv[1], out = argv[6];
    fs::create_directories(out);
    auto q = load<uint64_t>(argv[2]);
    size_t n = q.size() / 15;
    auto scores = load<float>(argv[3]);
    unsigned stride = std::stoul(argv[4]);
    auto ev = load<Four>(dir / "events.bin");
    auto small = load<uint8_t>(dir / "small-ranks.bin");
    auto group = load<uint32_t>(dir / "groups.bin");
    std::ifstream sf(argv[5]);
    std::vector<Option> opts;
    Option opt;
    while (sf >> opt.name >> opt.mode >> opt.col >> opt.scope >> opt.cap >> opt.parameter >>
           opt.per_byte)
        opts.push_back(opt);
    if (opts.empty() || !sf.eof())
        throw std::runtime_error("invalid options");
    int verify = std::stoi(argv[7]);
    std::vector<uint16_t> matched_caps;
    if (verify == 2)
        matched_caps = load<uint16_t>(out / "paired-cap.bin");
    std::unique_ptr<Model> legacy_model;
    Config legacy_cfg;
    if (argc == 11) {
        legacy_model = std::make_unique<Model>(argv[8], argv[10], false, false);
        legacy_cfg = configs(argv[9]).at(0);
    }
    bool any_layers = std::any_of(opts.begin(), opts.end(),
                                  [](const auto &o) { return o.mode.starts_with("layer-"); });
    std::vector<float> level_data, raw_features;
    std::vector<uint8_t> level_ranks;
    if (any_layers) {
        raw_features = load<float>(dir / "features.bin");
        level_data = load<float>(dir / "level-features.bin");
        level_ranks = load<uint8_t>(dir / "level-ranks.bin");
    }
    std::ifstream bank(dir / "bank.bin", std::ios::binary);
    unsigned ng = read_one<uint32_t>(bank);
    std::vector<std::vector<unsigned>> slots(ng);
    for (unsigned i = 0; i < group.size(); ++i)
        slots.at(group[i]).push_back(i);
    std::vector<std::vector<uint8_t>> ranks(opts.size(), std::vector<uint8_t>(n * 5));
    std::vector<std::vector<uint16_t>> wire(opts.size(), std::vector<uint16_t>(ng));
    std::vector<std::vector<uint16_t>> kept_rows(opts.size(), std::vector<uint16_t>(ng));
    std::ofstream captures(out / "packets.bin", std::ios::binary);
    unsigned first = 0;
    for (unsigned j = 0; j < ng; ++j) {
        Design g = restore(bank);
        size_t nr = g.p.rows.size();
        Slate cloud_order;
        if (legacy_model)
            cloud_order = legacy_model->server(g.anchor, 512);
        std::map<std::tuple<int, int, bool, bool, bool>, Prefix> orders;
        std::vector<unsigned> stamp(nr, 0), length(nr, 0);
        for (unsigned k = 0; k < opts.size(); ++k) {
            const auto &o = opts[k];
            unsigned allowed = verify == 2 ? std::min<unsigned>(o.cap, matched_caps.at(j)) : o.cap;
            Bytes bytes;
            bool legacy = false, sm = o.mode == "small";
            bool alternate = o.mode == "legacyalt";
            bool layers = o.mode.starts_with("layer-");
            bool whole_steps = o.mode == "layer-full-risk";
            auto mode = layers ? o.mode.substr(6) : o.mode;
            if (whole_steps)
                mode = "risk";
            unsigned smallidx = std::max(0, o.col);
            Program plan{g.p.fallback, {}, g.p.repeat, g.p.exclude};
            unsigned expected = 0;
            if (o.mode == "reference") {
                bytes = g.legacy;
                legacy = true;
            } else if (sm) {
                bytes = g.smaller.at(smallidx);
            } else if (alternate) {
                auto c = legacy_cfg;
                c.pruning = unsigned(o.parameter);
                c.budget = o.cap + 20;
                c.base_percent = std::array<unsigned, 3>{25, 50, 75}.at(o.scope / 3);
                c.depth = c.promote = std::array<unsigned, 3>{2, 4, 8}.at(o.scope % 3);
                Packet previous(encode(*legacy_model, cloud_order, g.anchor, c));
                for (unsigned i = 0; i < previous.rows.size(); ++i) {
                    auto v = canonical(previous.rows[i], plan.fallback);
                    if (!v.empty())
                        plan.rows.push_back({previous.inventory[i], std::move(v), true});
                }
                bytes = encode_program(plan);
                kept_rows[k][j] = plan.rows.size();
            } else {
                std::vector<unsigned> selected;
                if (o.mode == "exact" || o.mode == "gate") {
                    double sum = 0;
                    for (unsigned i = 0; i < nr; ++i)
                        if (g.p.rows[i].incumbent)
                            sum += scores[size_t(first + i) * stride + o.col];
                    if (o.mode == "exact" || sum >= o.parameter)
                        for (unsigned i = 0; i < nr; ++i)
                            if (g.p.rows[i].incumbent) {
                                selected.push_back(i);
                                length[i] = g.p.rows[i].targets.size();
                            }
                } else if (o.mode != "empty") {
                    auto key = std::make_tuple(o.col, o.scope, o.per_byte, layers, whole_steps);
                    auto [it, init] = orders.try_emplace(key);
                    if (init) {
                        if (layers)
                            it->second =
                                layer_order(g, scores.data() + size_t(first) * stride, stride,
                                            raw_features.data() + size_t(first) * NF,
                                            level_data.data() + size_t(first) * 32, o, whole_steps);
                        else
                            it->second =
                                make_order(g, scores.data() + size_t(first) * stride, stride, o);
                    }
                    auto &p = it->second;
                    if (allowed < p.wire.front())
                        throw std::runtime_error("cap below fallback");
                    size_t count =
                        std::upper_bound(p.wire.begin(), p.wire.end(), allowed) - p.wire.begin() - 1;
                    if (mode == "mass" || mode == "risk") {
                        double want =
                            mode == "mass" ? o.parameter * p.total.back() : p.total.back() - o.parameter;
                        size_t needed =
                            std::lower_bound(p.total.begin(), p.total.end(), std::max(0., want)) -
                            p.total.begin();
                        count = std::min(count, needed);
                    } else if (mode == "fraction")
                        count = std::min(count, size_t(std::ceil(o.parameter * p.order.size())));
                    else if (mode != "cap")
                        throw std::runtime_error("unknown policy");
                    for (size_t step = 0; step < count; ++step) {
                        unsigned i = p.order[step];
                        if (stamp[i] != k + 1) {
                            selected.push_back(i);
                            stamp[i] = k + 1;
                        }
                        length[i] = p.length[step];
                    }
                    expected = p.wire[count];
                }
                bool materialize = verify || !expected || j % 251 == 0;
                for (unsigned i : selected) {
                    stamp[i] = k + 1;
                    if (whole_steps && length[i] != g.p.rows[i].targets.size())
                        throw std::logic_error("whole-row control selected only part of a row");
                    if (materialize) {
                        plan.rows.push_back(g.p.rows[i]);
                        plan.rows.back().targets.resize(length[i]);
                    }
                }
                if (materialize) {
                    bytes = encode_program(plan);
                    if (expected && expected != bytes.size())
                        throw std::runtime_error("wrong marginal byte cost");
                } else
                    bytes.resize(expected);
                kept_rows[k][j] = selected.size();
                if ((o.mode == "exact" || o.mode == "gate") && bytes.size() > g.legacy.size()) {
                    bytes = g.legacy;
                    legacy = true;
                }
            }
            // The threshold is a downlink cap; all decoders also reserve 20 bytes of history.
            if (bytes.size() > 1004 && (sm || alternate)) {
                bytes = g.legacy;
                legacy = true;
                sm = false;
                alternate = false;
            }
            if (bytes.size() > 1004 || (expected && bytes.size() > allowed))
                throw std::runtime_error("cap exceeded");
            if (legacy != bool(bytes[0] & 64))
                throw std::runtime_error("wire-format dispatch mismatch");
            wire[k][j] = bytes.size();
            if (legacy) {
                Packet orig(bytes);
                kept_rows[k][j] = std::count_if(orig.rows.begin(), orig.rows.end(),
                                                [](auto &r) { return !r.empty(); });
            } else if (sm)
                kept_rows[k][j] = decode_program(bytes).rows.size();
            if (verify)
                write_vec(captures, bytes);
            // In confirmation decode the actual packet. In search, use the exact per-source rank
            // identity.
            Program decoded;
            std::unordered_map<Id, const Slate *> by_source;
            if (!(bytes[0] & 64) && (verify || alternate)) {
                decoded = decode_program(bytes);
                for (const auto &r : decoded.rows)
                    by_source[r.source] = &r.targets;
            }
            for (unsigned slot : slots[j]) {
                auto *rec = q.data() + size_t(slot) * 15;
                Id h[6];
                std::copy_n(rec + 3, 6, h);
                for (unsigned t = 1; t < rec[2]; ++t) {
                    size_t at = size_t(slot) * 5 + t - 1;
                    auto e = ev[at];
                    unsigned rank0 = e[0];
                    if (legacy)
                        rank0 = e[1];
                    else if (sm)
                        rank0 = small[at * NB + smallidx];
                    else if (e[3] && stamp[e[3] - 1 - first] == k + 1) {
                        rank0 = layers ? level_ranks[at * 8 + length[e[3] - 1 - first] - 1] : e[2];
                    }
                    if ((verify || alternate) && !legacy) {
                        auto found = by_source.find(h[t - 1]);
                        static const Slate empty;
                        auto top =
                            rank(decoded.fallback, found == by_source.end() ? empty : *found->second, h,
                                 t, decoded.repeat, decoded.exclude, t > 1);
                        auto got = rank_of(top, h[t]);
                        if (alternate)
                            rank0 = got;
                        if (got != rank0 || (t == 1 && got != e[1]))
                            throw std::runtime_error("decoded ranking diverged from intervention");
                        if (t == 1 &&
                            top != rank(g.p.fallback, {}, h, 1, g.p.repeat, g.p.exclude, false))
                            throw std::runtime_error("first screen changed");
                    }
                    ranks[k][at] = rank0;
                }
            }
        }
        first += nr;
    }
    if (size_t(first) * stride != scores.size())
        throw std::runtime_error("misaligned score matrix");
    std::ofstream out_r(out / "ranks.bin", std::ios::binary), out_b(out / "bytes.bin", std::ios::binary),
        out_k(out / "kept.bin", std::ios::binary);
    for (unsigned k = 0; k < opts.size(); ++k) {
        out_r.write(reinterpret_cast<char *>(ranks[k].data()), ranks[k].size());
        out_b.write(reinterpret_cast<char *>(wire[k].data()), wire[k].size() * 2);
        out_k.write(reinterpret_cast<char *>(kept_rows[k].data()), kept_rows[k].size() * 2);
    }
    if (!out_r || !out_b || !out_k || !captures)
        throw std::runtime_error("result write failed");
}
