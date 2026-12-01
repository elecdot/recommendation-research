#include "bank.hpp"

int main(int argc, char **argv) {
    if (argc != 7)
        throw std::runtime_error("usage: bank MODEL AUX QUERIES CONFIG SERVER OUTPUT");
    fs::path out = argv[6];
    fs::create_directories(out);
    Model m(argv[1], argv[5], false, false);
    Aux u(argv[2]);
    auto cfg = configs(argv[4]).at(0);
    if (cfg.repeat && !cfg.history_open)
        throw std::runtime_error("this encoder assumes redisplayable observed IDs");
    auto query = load<uint64_t>(argv[3]);
    size_t N = query.size() / 15;
    std::map<Id, std::vector<unsigned>> groups;
    for (unsigned i = 0; i < N; ++i)
        groups[query[i * 15 + 3]].push_back(i);
    std::ofstream bank(out / "bank.bin", std::ios::binary),
        features(out / "features.bin", std::ios::binary), labels(out / "labels.bin", std::ios::binary),
        meta(out / "rows.bin", std::ios::binary), anchors(out / "anchors.bin", std::ios::binary);
    write_one(bank, uint32_t(groups.size()));
    using Event = std::array<uint32_t, 4>; // fallback rank, routed-reference rank, proposed rank, global
                                           // row plus one
    std::vector<Event> events(N * 5);
    std::vector<uint8_t> bench(N * 5 * NB);
    std::vector<uint32_t> group_id(N);
    unsigned row0 = 0, gidx = 0;
    for (auto &[a, slots] : groups) {
        auto order = m.server(a, 512);
        Design g{a, encode(m, order, a, cfg), {}, {}};
        Packet ref(g.legacy);
        g.p.repeat = ref.repeat;
        g.p.exclude = ref.exclude;
        unsigned f = std::min<size_t>(ref.inventory.size(), ref.exclude ? 15 : 10);
        g.p.fallback.assign(ref.inventory.begin(), ref.inventory.begin() + f);
        std::vector<Program> smallp;
        for (unsigned cap : caps) {
            auto c = cfg;
            c.budget = cap;
            auto b = encode(m, order, a, c);
            Packet sm(b);
            Program sp{g.p.fallback, {}, ref.repeat, ref.exclude};
            for (unsigned i = 0; i < sm.rows.size(); ++i) {
                auto offered = sm.rows[i];
                offered.resize(std::min<size_t>(offered.size(), c.promote));
                auto v = canonical(offered, sp.fallback);
                if (!v.empty())
                    sp.rows.push_back({sm.inventory[i], std::move(v), true});
            }
            // Both the smaller legacy grid and row-selection methods use the same decoder and first
            // screen.
            g.smaller.push_back(encode_program(sp));
            smallp.push_back(std::move(sp));
        }
        std::unordered_map<Id, unsigned> rindex;
        std::unordered_set<Id> visited;
        std::unordered_map<Id, int> order_index;
        for (unsigned i = 0; i < order.size(); ++i)
            order_index.emplace(order[i], i);
        auto ac = m.code.find(a);
        int ai = ac == m.code.end() ? -1 : ac->second;
        const auto &edges = cfg.shared ? m.shared : m.direct;
        auto add = [&](Id s, const Slate *original) {
            if (!visited.insert(s).second)
                return;
            auto sc = m.code.find(s);
            if (sc == m.code.end())
                return;
            int idx = sc->second;
            Slate v;
            if (original) {
                v = *original;
                v.resize(std::min<size_t>(v.size(), cfg.promote));
            } else
                for (int k = edges.ptr[idx]; k < edges.ptr[idx + 1] && v.size() < cfg.depth; ++k) {
                    Id dest = m.raw[edges.dest[k]];
                    if (ref.position(dest) >= 0)
                        v.push_back(dest);
                }
            if (v.empty())
                return;
            v = canonical(v, g.p.fallback);
            if (v.empty())
                return;
            rindex.emplace(s, g.p.rows.size());
            g.p.rows.push_back({s, std::move(v), original != nullptr});
        };
        // First recover every effective reference row, then add unshipped conditional rows on the same
        // inventory.
        for (unsigned i = 0; i < ref.rows.size(); ++i)
            if (!ref.rows[i].empty())
                add(ref.inventory[i], &ref.rows[i]);
        add(a, nullptr);
        for (unsigned i = 0; i < std::min<size_t>(160, order.size()); ++i)
            add(order[i], nullptr);
        if (ai >= 0)
            for (int j = u.reach.ptr[ai]; j < std::min(u.reach.ptr[ai + 1], u.reach.ptr[ai] + 96); ++j)
                add(m.raw[u.reach.dest[j]], nullptr);
        std::vector<Label> lab(g.p.rows.size());
        double cloud_total = 6.;
        if (ai >= 0)
            for (int k = m.server_edges.ptr[ai]; k < m.server_edges.ptr[ai + 1]; ++k)
                cloud_total += m.server_edges.val[k];
        for (const auto &r : g.p.rows) {
            int si = m.code.at(r.source);
            Id prefix[2] = {a, r.source};
            auto base = rank(g.p.fallback, {}, prefix, 2, g.p.repeat, g.p.exclude);
            auto routed = rank(g.p.fallback, r.targets, prefix, 2, g.p.repeat, g.p.exclude);
            auto probability = [&](Id dest) {
                auto it = m.code.find(dest);
                if (it == m.code.end())
                    return 0.;
                return (lookup(u.next, si, it->second) + 5. * m.pop[it->second] / m.total) /
                       (u.nextsum[si] + 5.);
            };
            double dh = 0, dd = 0, fmass = 0, turnover = 0, reorder = 0;
            for (unsigned i = 0; i < base.size(); ++i) {
                auto p = probability(base[i]);
                fmass += p;
                dh -= p;
                dd -= p * dcg(i + 1);
            }
            for (unsigned i = 0; i < routed.size(); ++i) {
                auto p = probability(routed[i]);
                dh += p;
                dd += p * dcg(i + 1);
                auto old = rank_of(base, routed[i]);
                turnover += !old;
                reorder += std::abs(dcg(i + 1) - dcg(old));
            }
            double ar = ai >= 0 ? u.anchors[ai] : 0;
            double reached = lookup(u.reach, ai, si);
            double prior = (lookup(m.server_edges, ai, si) + 6. * m.pop[si] / m.total) / cloud_total;
            double va = (reached + 12 * u.typical * prior) / (ar + 12.);
            auto oi = order_index.find(r.source);
            int pos = oi == order_index.end() ? 513 : oi->second + 1;
            unsigned fresh_ids =
                std::find(g.p.fallback.begin(), g.p.fallback.end(), r.source) == g.p.fallback.end();
            for (Id id : r.targets)
                fresh_ids +=
                    std::find(g.p.fallback.begin(), g.p.fallback.end(), id) == g.p.fallback.end();
            double cost = 2. + r.targets.size() + 4 * fresh_ids;
            Feat x = {float(va),
                      float(prior),
                      float(reached),
                      float(ar),
                      float(u.nextsum[si]),
                      float(m.pop[si] / m.total),
                      float(1. / pos),
                      float(dh),
                      float(dd),
                      float(turnover / 10),
                      float(reorder),
                      float(fmass),
                      float(probability(r.source)),
                      float(r.targets.size()),
                      float(cost),
                      float(r.incumbent),
                      float(r.source == a),
                      float(u.typical)};
            features.write(reinterpret_cast<char *>(x.data()), sizeof(x));
            Four ids = {a, r.source, uint32_t(r.incumbent), uint32_t(slots.size())};
            meta.write(reinterpret_cast<char *>(ids.data()), sizeof(ids));
        }
        for (unsigned slot : slots) {
            auto *q = query.data() + 15 * slot;
            unsigned len = q[2];
            group_id[slot] = gidx;
            Id h[6];
            std::copy_n(q + 3, 6, h);
            for (unsigned t = 1; t < len; ++t) {
                auto base = rank(g.p.fallback, {}, h, t, g.p.repeat, g.p.exclude, t > 1);
                bool active = false;
                auto rr = ref.rank(h, t, active);
                auto ri = rindex.find(h[t - 1]);
                bool has = t > 1 && ri != rindex.end();
                auto actual =
                    has ? rank(g.p.fallback, g.p.rows[ri->second].targets, h, t, g.p.repeat, g.p.exclude)
                        : base;
                if ((has && g.p.rows[ri->second].incumbent ? actual : base) != rr)
                    throw std::runtime_error("incumbent translation changed a ranked ID");
                Id y = h[t];
                unsigned br = rank_of(base, y), pr = rank_of(actual, y);
                events[slot * 5 + t - 1] = {br, rank_of(rr, y), pr, has ? row0 + ri->second + 1 : 0};
                if (has) {
                    auto &l = lab[ri->second];
                    l[0]++;
                    l[1] += (!br && pr);
                    l[2] += (br && !pr);
                    l[3] += dcg(pr) - dcg(br);
                    l[4] += (br != pr);
                    l[5] += (t == 2);
                }
                for (unsigned j = 0; j < NB; ++j) {
                    const auto &sp = smallp[j];
                    const Slate *row = nullptr;
                    if (t > 1)
                        for (const auto &s : sp.rows)
                            if (s.source == h[t - 1]) {
                                row = &s.targets;
                                break;
                            }
                    auto ranked = row ? rank(sp.fallback, *row, h, t, sp.repeat, sp.exclude) : base;
                    bench[(slot * 5 + t - 1) * NB + j] = rank_of(ranked, y);
                }
            }
        }
        save(bank, g);
        labels.write(reinterpret_cast<char *>(lab.data()), lab.size() * sizeof(Label));
        Four summary = {a, row0, unsigned(g.p.rows.size()), unsigned(slots.size())};
        anchors.write(reinterpret_cast<char *>(summary.data()), sizeof(summary));
        row0 += g.p.rows.size();
        ++gidx;
    }
    auto dump = [&](const char *name, const auto &rows) {
        std::ofstream f(out / name, std::ios::binary);
        f.write(reinterpret_cast<const char *>(rows.data()), rows.size() * sizeof(rows[0]));
        if (!f)
            throw std::runtime_error("write failed");
    };
    dump("events.bin", events);
    dump("small-ranks.bin", bench);
    dump("groups.bin", group_id);
    if (!bank || !features || !labels || !anchors || !meta)
        throw std::runtime_error("bank write failed");
    std::cout << "anchors " << gidx << " potential rows " << row0 << " refreshes " << N << "\n";
}
