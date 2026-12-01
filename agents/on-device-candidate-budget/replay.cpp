#include "cloud.hpp"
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
