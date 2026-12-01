// Cloud packet construction and offline evaluation, compiled with C++20.
#include <array>
#include <bit>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include "packet.hpp"
#include "factor.hpp"

namespace fs = std::filesystem;
static_assert(std::endian::native == std::endian::little);

template<class T> std::vector<T> load(fs::path path) {
    std::ifstream f(path, std::ios::binary | std::ios::ate);
    if (!f || f.tellg() % sizeof(T)) throw std::runtime_error("invalid file: " + path.string());
    std::vector<T> v(size_t(f.tellg()) / sizeof(T));
    f.seekg(0);
    f.read(reinterpret_cast<char*>(v.data()), v.size() * sizeof(T));
    if (!f) throw std::runtime_error("read failed: " + path.string());
    return v;
}

struct Edges {
    std::vector<int32_t> ptr, dest;
    std::vector<float> val;
    Edges(const fs::path &d, const std::string &tag) :
        ptr(load<int32_t>(d / (tag + "_ptr.bin"))), dest(load<int32_t>(d / (tag + "_ix.bin"))),
        val(load<float>(d / (tag + "_val.bin"))) {}
};

struct FactorKey {
    std::vector<Id> items;
    unsigned depth;
    bool shared;
    bool operator==(const FactorKey &) const = default;
};

struct FactorHash {
    size_t operator()(const FactorKey &key) const {
        size_t hash=key.depth*2+key.shared;
        for (Id id : key.items) hash=(hash^id)*1099511628211ull;
        return hash;
    }
};

struct Model {
    std::vector<Id> raw;
    std::unordered_map<Id, int> code;
    std::vector<float> pop;
    std::vector<int> popular;
    double total;
    Edges direct, shared, server_edges;
    std::vector<Edges> by_age;
    std::vector<int8_t> left, right;
    mutable std::unordered_map<FactorKey,Bytes,FactorHash> local_factors;
    mutable size_t cached_factor_bytes = 0;
    int dim;
    Model(const fs::path &d, const std::string &server_tag, bool needs_age) :
        raw(load<Id>(d / "raw.bin")), pop(load<float>(d / "pop.bin")),
        direct(d,"direct"), shared(d,"shared"), server_edges(d,server_tag), left(load<int8_t>(d / "left.bin")),
        right(load<int8_t>(d / "right.bin")), dim(left.size()/raw.size()) {
        total = std::accumulate(pop.begin(), pop.end(), 0.);
        for (size_t i = 0; i < raw.size(); ++i) code.emplace(raw[i], i);
        popular.resize(raw.size());
        std::iota(popular.begin(), popular.end(), 0);
        std::sort(popular.begin(), popular.end(), [&](int a, int b) {
            return pop[a] == pop[b] ? raw[a] < raw[b] : pop[a] > pop[b];
        });
        if (needs_age) for (int i=1;i<=5;++i) by_age.emplace_back(d,"age"+std::to_string(i));
    }

    std::vector<Id> server(Id anchor, size_t limit) const {
        const auto &e = server_edges;
        std::unordered_map<int, double> scores;
        auto found = code.find(anchor);
        if (found != code.end()) {
            int k = found->second;
            for (int j=e.ptr[k]; j<e.ptr[k+1]; ++j) scores[e.dest[j]] = e.val[j];
        }
        limit = std::min(limit, raw.size());
        for (size_t j=0; j<limit; ++j) scores.try_emplace(popular[j], 0.);
        std::vector<std::pair<double, Id>> ranked;
        for (auto [k,v] : scores) ranked.emplace_back(-(v+6.*pop[k]/total), raw[k]);
        std::partial_sort(ranked.begin(), ranked.begin()+limit, ranked.end());
        std::vector<Id> result;
        for (size_t i=0; i<limit; ++i) result.push_back(ranked[i].second);
        return result;
    }
};

// Remove a row entry only when a reconstructed age-one slate has the same top-K set
// (mode 1) or order (mode 2). Later histories and byte-dependent inventories can differ.
std::vector<Id> prune_row(std::vector<Id> row, const std::vector<Id> &pool, unsigned n,
                          const std::unordered_map<Id,unsigned> &index,
                          Id anchor, Id source, const Config &cfg) {
    if (!cfg.pruning || row.empty()) return row;
    auto slate=[&](const std::vector<Id> &entries) {
        std::vector<Id> top;
        auto offer=[&](Id id) {
            if (cfg.exclude && (id==anchor || id==source)) return;
            if (top.size()<10 && std::find(top.begin(),top.end(),id)==top.end()) top.push_back(id);
        };
        if (cfg.repeat) {
            offer(source);
            if (cfg.history_open || index.contains(anchor) || std::find(entries.begin(),entries.end(),anchor)!=entries.end())
                offer(anchor);
        }
        for (auto id:entries) offer(id);
        for (unsigned i=0;i<n && top.size()<10;++i) offer(pool[i]);
        if (cfg.pruning==1) std::sort(top.begin(),top.end());
        return top;
    };
    auto target=slate(row);
    for (size_t i=row.size();i>0;--i) {
        auto shortened=row;
        shortened.erase(shortened.begin()+i-1);
        if (slate(shortened)==target) row=std::move(shortened);
    }
    return row;
}

Bytes encode(const Model &m, const std::vector<Id> &order, Id anchor, const Config &cfg, unsigned asset=0) {
    unsigned room = cfg.budget - header_bytes - 20;
    unsigned id_cost=4+asset;
    unsigned n = std::min<size_t>(room/id_cost, order.size());
    // With displayable browsing history, at most K fallback IDs can enter the top K.
    // Excluding at most five observed IDs needs K+5 fallback positions.
    bool minimal = cfg.format==ids && (cfg.history_open || cfg.exclude);
    if (minimal) n = std::min(n,cfg.exclude ? 15u : 10u);
    unsigned featured = 0;
    unsigned policy_flags=(cfg.repeat<<3) | (cfg.shuffle<<4) | (cfg.history_open<<5) | (cfg.exclude<<7);
    if (cfg.format==age_lists) {
        unsigned width=std::min<unsigned>(order.size(),room/20);
        if (cfg.history_open || cfg.exclude) width=std::min(width,15u);
        std::vector<std::vector<Id>> slates;
        auto source=m.code.find(anchor);
        for (const auto &edges:m.by_age) {
            std::unordered_map<Id,double> scores;
            // A rank-based prior shrinks sparse age-specific counts toward the chosen cloud ranker.
            for (size_t i=0;i<std::min<size_t>(256,order.size());++i) scores[order[i]]=2./(1.+i);
            if (source!=m.code.end()) {
                int k=source->second;
                for (int p=edges.ptr[k];p<edges.ptr[k+1];++p) scores[m.raw[edges.dest[p]]]+=edges.val[p];
            }
            std::vector<std::pair<double,Id>> ranking;
            for (auto [id,s]:scores) ranking.emplace_back(-s,id);
            if (ranking.size()<width) throw std::runtime_error("insufficient age candidates");
            std::partial_sort(ranking.begin(),ranking.begin()+width,ranking.end());
            std::vector<Id> slate;
            for (unsigned i=0;i<width;++i) slate.push_back(ranking[i].second);
            slates.push_back(std::move(slate));
        }
        if (asset) {
            std::unordered_set<Id> present;
            unsigned feasible=0;
            for (;feasible<width;++feasible) {
                for (const auto &s:slates) present.insert(s[feasible]);
                if (20*(feasible+1)+asset*present.size()>room) break;
            }
            width=feasible;
        }
        Bytes b;
        append(b,age_lists|policy_flags,1); append(b,0,1); append(b,0,2);
        append(b,width,2); append(b,0,2);
        for (const auto &s:slates) for (unsigned i=0;i<width;++i) append(b,s[i],4);
        return b;
    }
    if (uses_factors(cfg.format)) {
        n = std::min<size_t>(order.size(), std::max(room/(id_cost+2*cfg.depth), room*cfg.base_percent/(100*id_cost)));
        featured = std::min(n, (room-id_cost*n)/(2*cfg.depth));
    } else if (cfg.format != ids) {
        n = std::min(n, std::max(10u, room*cfg.base_percent/(100*id_cost)));
    }
    std::vector<Id> pool(order.begin(), order.begin()+n);
    std::unordered_map<Id,unsigned> index;
    for (unsigned i=0; i<n; ++i) index.emplace(pool[i], i);
    Bytes details;
    unsigned remain = room - id_cost*n;
    std::unordered_set<Id> branch_only;
    unsigned rows = 0;
    unsigned index_bytes = (cfg.format==local ? n : room/id_cost) <= 256 ? 1 : 2;
    if (cfg.format==flat_expanded) {
        const auto &e=cfg.shared ? m.shared : m.direct;
        for (unsigned rank=0;rank<cfg.depth && remain>=id_cost;++rank)
            for (unsigned i=0;i<n && remain>=id_cost;++i) {
                int k=m.code.at(pool[i]);
                if (rank>=unsigned(e.ptr[k+1]-e.ptr[k])) continue;
                Id id=m.raw[e.dest[e.ptr[k]+rank]];
                if (index.emplace(id,pool.size()).second) {pool.push_back(id);remain-=id_cost;}
            }
    } else if (uses_factors(cfg.format)) {
        if (cfg.format==conditional_embedding) {
            FactorKey key{{pool.begin(),pool.begin()+featured},cfg.depth,cfg.shared};
            auto cached=m.local_factors.find(key);
            if (cached!=m.local_factors.end()) {
                details=cached->second;
            } else {
            const auto &e=cfg.shared ? m.shared : m.direct;
            std::vector<Entry> entries;
            for (unsigned i=0;i<featured;++i) {
                int k=m.code.at(pool[i]);
                float norm=0;
                size_t begin=entries.size();
                for (int j=e.ptr[k];j<e.ptr[k+1];++j) {
                    auto found=index.find(m.raw[e.dest[j]]);
                    if (found!=index.end() && found->second<featured) {
                        float value=std::log1p(e.val[j]);
                        entries.push_back({i,found->second,value});
                        norm+=value*value;
                    }
                }
                if (norm>0) for (size_t j=begin;j<entries.size();++j) entries[j].weight/=std::sqrt(norm);
            }
            details=factorize(entries,featured,cfg.depth);
            if (m.cached_factor_bytes>128*1024*1024) {
                m.local_factors.clear();
                m.cached_factor_bytes=0;
            }
            m.cached_factor_bytes+=details.size()+key.items.size()*sizeof(Id)+64;
            m.local_factors.emplace(std::move(key),details);
            }
        } else {
            for (auto *table : {&m.left, &m.right})
                for (unsigned i=0; i<featured; ++i) {
                    auto off = size_t(m.code.at(pool[i]))*m.dim;
                    details.insert(details.end(), table->begin()+off, table->begin()+off+cfg.depth);
                }
        }
        remain -= details.size();
        rows = featured;
    } else if (cfg.format != ids) {
        const auto &edges = cfg.shared ? m.shared : m.direct;
        for (unsigned i=0; i<n && remain>=1+(cfg.format==branch?4:index_bytes); ++i) {
            size_t cursor = details.size();
            details.push_back(0);
            --remain;
            ++rows;
            int src = m.code.at(pool[i]);
            std::vector<Id> candidates;
            for (int p=edges.ptr[src]; p<edges.ptr[src+1] && candidates.size()<cfg.depth; ++p) {
                Id id = m.raw[edges.dest[p]];
                if (cfg.format!=local || index.contains(id)) candidates.push_back(id);
            }
            candidates=prune_row(std::move(candidates),pool,n,index,anchor,pool[i],cfg);
            for (Id id:candidates) {
                if (cfg.format == branch) {
                    bool novel = !index.contains(id) && !branch_only.contains(id);
                    unsigned cost=4+(novel?asset:0);
                    if (remain<cost) break;
                    append(details, id, 4);
                    if (novel && asset) branch_only.insert(id);
                    remain -= cost;
                } else {
                    auto found = index.find(id);
                    if (found == index.end()) {
                        if (cfg.format == local) continue;
                        if (remain<id_cost+index_bytes) break;
                        found = index.emplace(id, pool.size()).first;
                        pool.push_back(id);
                        remain -= id_cost;
                    }
                    if (remain<index_bytes) break;
                    append(details, found->second, index_bytes);
                    remain -= index_bytes;
                }
                ++details[cursor];
            }
        }
    }
    for (unsigned i=n; !minimal && remain>=4 && i<order.size(); ++i) {
        unsigned cost=branch_only.contains(order[i]) ? 4 : id_cost;
        if (remain<cost) continue;
        if (index.emplace(order[i],pool.size()).second) {
            pool.push_back(order[i]);
            remain -= cost;
        }
    }
    Bytes bytes;
    if (n>4095) throw std::runtime_error("base too large");
    unsigned flags = cfg.format | policy_flags | ((index_bytes==1) << 6);
    append(bytes,flags,1); append(bytes,cfg.depth,1); append(bytes,n | (cfg.promote << 12),2);
    append(bytes,rows,2); append(bytes,pool.size(),2);
    for (Id id : pool) append(bytes,id,4);
    bytes.insert(bytes.end(),details.begin(),details.end());
    if (bytes.size()>cfg.budget) throw std::runtime_error("byte budget exceeded");
    return bytes;
}

struct Session {
    unsigned slot, length;
    std::array<Id,6> item;
};

std::vector<Config> configs(const std::string &file) {
    std::ifstream f(file);
    std::vector<Config> out;
    Config c;
    int kind;
    while (f>>c.name>>kind>>c.budget>>c.base_percent>>c.depth>>c.promote>>c.repeat>>c.shuffle>>c.shared>>c.cloud>>c.history_open>>c.exclude>>c.pruning>>c.control) {
        c.format = Format(kind);
        if (kind<0 || kind>7 || c.budget<68 || c.budget>16384 || c.depth>32 || c.promote>10)
            throw std::runtime_error("invalid configuration: "+c.name);
        out.push_back(c);
    }
    if (out.empty() || !f.eof()) throw std::runtime_error("invalid config file");
    return out;
}

#include "category.hpp"
#include "precision.hpp"

int main(int argc, char **argv) {
    if (argc>1 && std::string(argv[1])=="--categories") return category_main(argc,argv);
    if (argc>1 && std::string(argv[1])=="--precision") return precision_main(argc,argv);
    if (argc >= 4 && std::string(argv[1])=="--decode") {
        Packet packet(load<uint8_t>(argv[2]));
        std::vector<Id> history;
        for (int i=3;i<argc;++i) history.push_back(std::stoul(argv[i]));
        if (history.size()>5) throw std::runtime_error("history exceeds the protocol horizon");
        bool active=false;
        for (auto id:packet.rank(history.data(),history.size(),active)) std::cout<<id<<" ";
        std::cout<<"\n"; return 0;
    }
    if (argc==7 && std::string(argv[1])=="--packet") {
        auto c=configs(argv[3]).at(0);
        Model model(argv[2],argv[6],c.format==age_lists);
        Id root=std::stoul(argv[4]);
        auto order=model.server(root,std::max(512u,(c.budget-8)/4));
        auto bytes=encode(model,order,root,c);
        std::ofstream out(argv[5],std::ios::binary);
        out.write(reinterpret_cast<const char*>(bytes.data()),bytes.size()); return out?0:1;
    }
    if (argc<6 || argc>8) throw std::runtime_error("usage: replay SNAPSHOT QUERY CONFIG OUTPUT SERVER_RELATION [ASSET_BYTES [PREFIX]]");
    unsigned asset=argc>=7?std::stoul(argv[6]):0;
    unsigned prefix=argc==8?std::stoul(argv[7]):1;
    if (prefix!=1 && prefix!=2) throw std::runtime_error("unsupported refresh prefix");
    bool emit_relation=argc==8;
    unsigned fields=emit_relation?4:3;
    auto cs = configs(argv[3]);
    bool needs_age=std::any_of(cs.begin(),cs.end(),[](const auto &c){return c.format==age_lists;});
    Model m(argv[1],argv[5],needs_age);
    auto input = load<uint64_t>(argv[2]);
    if (input.size()%15) throw std::runtime_error("invalid query data");
    std::vector<Session> sessions;
    for (size_t p=0; p<input.size(); p+=15) {
        Session s{unsigned(p/15), unsigned(input[p+2]), {}};
        if (s.length<2 || s.length>6) throw std::runtime_error("invalid session");
        std::copy_n(input.begin()+p+3, 6, s.item.begin());
        sessions.push_back(s);
    }
    std::sort(sessions.begin(),sessions.end(),[&](const auto &a,const auto &b){
        return std::lexicographical_compare(a.item.begin(),a.item.begin()+prefix,b.item.begin(),b.item.begin()+prefix);
    });
    unsigned max_pool = 512;
    for (const auto &c : cs) max_pool = std::max(max_pool,(c.budget-8)/4);
    std::ofstream output(argv[4], std::ios::binary);
    std::ofstream stats(std::string(argv[4])+".tsv");
    stats<<"name\tpackets\tbytes\tunique_ids\trow_slots\trequests\n";
    std::unordered_map<Id,std::vector<Id>> server_cache;
    // Each unique anchor needs only one cloud ranking, reused over budgets and sessions.
    auto order = [&](Id id)->const std::vector<Id>& {
        auto [it,inserted] = server_cache.try_emplace(id);
        if (inserted) it->second=m.server(id,max_pool);
        return it->second;
    };
    for (const auto &c : cs) {
        uint64_t sent=0, unique=0, row_slots=0, requests=0;
        std::vector<uint8_t> outcomes(sessions.size()*5*fields, 0);
        for (size_t begin=0; begin<sessions.size();) {
            size_t end=begin+1;
            const auto &first=sessions[begin].item;
            while (end<sessions.size() && std::equal(first.begin(),first.begin()+prefix,sessions[end].item.begin())) ++end;
            Id anchor=first[prefix-1];
            const std::vector<Id> *cloud_order=&order(anchor);
            std::vector<Id> mixed;
            if (prefix==2) {
                std::unordered_map<Id,double> fusion;
                for (unsigned age=0;age<2;++age) {
                    const auto &list=order(first[1-age]);
                    for (unsigned i=0;i<list.size();++i) fusion[list[i]]+=(age?.5:1.)/(6+i);
                }
                std::vector<std::pair<double,Id>> ranks;
                for (auto [id,score]:fusion) ranks.emplace_back(-score,id);
                size_t count=std::min<size_t>(max_pool,ranks.size());
                std::partial_sort(ranks.begin(),ranks.begin()+count,ranks.end());
                for (size_t j=0;j<count;++j) mixed.push_back(ranks[j].second);
                cloud_order=&mixed;
            }
            auto bytes=encode(m,*cloud_order,anchor,c,asset);
            Packet packet(bytes);
            if (bytes.size()+20+asset*packet.inventory.size()>c.budget)
                throw std::runtime_error("packet, history and item metadata exceed cap");
            auto multiplicity=end-begin;
            if (!c.cloud) {
                sent += multiplicity*bytes.size();
                requests += multiplicity;
                unique += multiplicity*packet.inventory.size();
                row_slots += multiplicity*(packet.rows.size()+packet.featured);
            }
            for (size_t k=begin; k<end; ++k) {
                const auto &s=sessions[k];
                for (unsigned t=prefix; t<s.length; ++t) {
                    Id target=s.item[t];
                    bool active=false, covered=false;
                    std::vector<Id> ranked, relation;
                    if (c.cloud) {
                        const auto &current=order(s.item[t-1]);
                        auto offer=[&](Id id) {
                            if (c.exclude && std::find(s.item.begin(),s.item.begin()+t,id)!=s.item.begin()+t) return;
                            if (ranked.size()<10 && std::find(ranked.begin(),ranked.end(),id)==ranked.end()) ranked.push_back(id);
                        };
                        if (c.repeat && t>1) for (int j=t-1;j>=0;--j) offer(s.item[j]);
                        if (c.depth>1 && t>1) {
                            std::unordered_map<Id,double> fusion;
                            for (unsigned age=0;age<std::min(t,c.depth);++age) {
                                const auto &previous=order(s.item[t-age-1]);
                                for (unsigned j=0;j<std::min<size_t>(64,previous.size());++j)
                                    fusion[previous[j]]+=std::pow(.5,age)/(6.+j);
                            }
                            std::vector<std::pair<double,Id>> scores;
                            for (auto [id,v]:fusion) scores.emplace_back(-v,id);
                            auto count=std::min<size_t>(16,scores.size());
                            std::partial_sort(scores.begin(),scores.begin()+count,scores.end());
                            for (unsigned j=0;j<count;++j) offer(scores[j].second);
                        }
                        for (Id id:current) {offer(id); if (ranked.size()==10) break;}
                        covered=std::find(ranked.begin(),ranked.end(),target)!=ranked.end();
                        sent+=48; unique+=10; ++requests;
                    } else {
                        unsigned observed=c.control==2 ? prefix : t;
                        ranked=packet.rank(s.item.data(),observed,active,emit_relation?&relation:nullptr,prefix,c.control!=1);
                        bool seen=std::find(s.item.begin(),s.item.begin()+observed,target)!=s.item.begin()+observed;
                        covered=(packet.position(target)>=0 || (packet.history_open && seen)) && !(packet.exclude && seen);
                    }
                    auto pos=std::find(ranked.begin(),ranked.end(),target);
                    size_t off=(size_t(s.slot)*5+t-1)*fields;
                    outcomes[off]=pos==ranked.end()?0:pos-ranked.begin()+1;
                    outcomes[off+1]=covered;
                    outcomes[off+2]=active;
                    if (emit_relation) outcomes[off+3]=std::find(relation.begin(),relation.end(),target)!=relation.end();
                    if (outcomes[off] && !covered) throw std::runtime_error("hit outside packet");
                }
            }
            begin=end;
        }
        output.write(reinterpret_cast<const char*>(outcomes.data()),outcomes.size());
        stats<<c.name<<'\t'<<sessions.size()<<'\t'<<sent<<'\t'<<unique<<'\t'<<row_slots<<'\t'<<requests<<'\n';
    }
    if (!output || !stats) throw std::runtime_error("result write failed");
}
