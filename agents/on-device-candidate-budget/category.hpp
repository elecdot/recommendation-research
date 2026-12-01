// Supplemental predictor with an explicitly charged taxonomy sidecar.
#pragma once
#include <map>

int category_main(int argc, char **argv) {
    if (argc!=10) throw std::runtime_error("usage: --categories SNAPSHOT QUERY CLICK_TAGS TABLE_TAGS CONFIG OUTPUT SERVER HYBRID");
    auto c=configs(argv[6]).at(0);
    const bool hybrid=std::stoi(argv[9])!=0;
    Model model(argv[2],argv[8],false);
    auto q=load<uint64_t>(argv[3]);
    auto click=load<uint16_t>(argv[4]);
    auto taxonomy=load<uint16_t>(argv[5]);
    const size_t ns=q.size()/15;
    if (click.size()!=6*ns || taxonomy.size()!=model.raw.size()) throw std::runtime_error("taxonomy shape mismatch");
    std::map<Id,std::vector<size_t>> groups;
    for (size_t i=0;i<ns;++i) groups[Id(q[i*15+3])].push_back(i);
    std::vector<uint8_t> out(8*ns*5*4,0);
    uint64_t total_bytes=0, catalog_tags=0, catalog_items=0;
    const unsigned quotas[]={0,3,6,10};
    for (const auto &[anchor,slots]:groups) {
        auto order=model.server(anchor,512);
        auto enc=c;
        enc.budget=1024-2-(hybrid?2:0); // current tag, plus two decoder-policy bytes in hybrid packets
        if (!hybrid) {
            enc.format=ids; enc.history_open=false; enc.repeat=false; enc.exclude=false;
            enc.promote=0; enc.depth=0; enc.base_percent=0; enc.pruning=0;
        }
        auto bytes=encode(model,order,anchor,enc,2);
        if (!hybrid) bytes[0]=(bytes[0]&7)|(c.repeat<<3)|(c.history_open<<5)|(c.exclude<<7);
        Packet packet(bytes);
        std::array<std::pair<unsigned,unsigned>,8> policies;
        for (unsigned ext=0;ext<2;++ext) for (unsigned qi=0;qi<4;++qi) {
            if (hybrid) {
                Bytes policy{uint8_t(ext),uint8_t(quotas[qi])};
                Reader reader{policy};
                unsigned flag=reader.read(1),quota=reader.read(1);
                policies[4*ext+qi]={flag,quota};
            } else {
                // The depth byte is unused by an ID list and carries both policy fields.
                bytes[1]=(ext<<6)|quotas[qi];
                policies[4*ext+qi]={bytes[1]>>6,bytes[1]&63};
            }
        }
        // Store uint16 labels in decoder inventory order, including distinct branch destinations.
        Bytes tags;
        for (Id id:packet.inventory) append(tags,taxonomy.at(model.code.at(id)),2);
        Reader tag_reader{tags};
        std::vector<unsigned> labels;
        std::unordered_map<unsigned,std::vector<Id>> by_category;
        for (Id id:packet.inventory) {
            unsigned label=tag_reader.read(2); labels.push_back(label);
            if (label!=65535) {by_category[label].push_back(id);catalog_tags+=slots.size();}
        }
        unsigned wire=bytes.size()+tags.size()+(hybrid?2:0);
        if (wire+22>1024) throw std::runtime_error("category cap exceeded");
        catalog_items+=slots.size()*labels.size();
        total_bytes+=slots.size()*wire;
        for (size_t slot:slots) {
            const auto *rec=&q[15*slot];
            Id h[6];std::copy_n(rec+3,6,h);
            for (unsigned t=1;t<rec[2];++t) {
                Id target=h[t];
                bool active=false;
                auto graph=packet.rank(h,t,active);
                int src=packet.position(h[t-1]);
                bool seen=std::find(h,h+t,target)!=h+t;
                bool covered=(packet.position(target)>=0 || (c.history_open&&seen)) && !(c.exclude&&seen);
                for (unsigned variant=0;variant<policies.size();++variant) {
                    auto [ext,quota]=policies[variant];
                    unsigned label=ext?click[slot*6+t-1]:(src>=0?labels[src]:65535);
                    auto category=by_category.find(label);
                        auto ranked=graph;
                        if (t>1 && (!hybrid || !active) && quota && category!=by_category.end()) {
                            ranked.clear();
                            auto offer=[&](Id id) {
                                if (c.exclude && std::find(h,h+t,id)!=h+t) return;
                                if (ranked.size()<10 && std::find(ranked.begin(),ranked.end(),id)==ranked.end()) ranked.push_back(id);
                            };
                            if (c.repeat) for (int j=t-1;j>=0;--j) if (c.history_open || packet.position(h[j])>=0) offer(h[j]);
                            for (size_t j=0;j<std::min<size_t>(quota,category->second.size());++j) offer(category->second[j]);
                            for (Id id:packet.inventory) {offer(id);if(ranked.size()==10) break;}
                        }
                        auto pos=std::find(ranked.begin(),ranked.end(),target);
                        size_t at=((variant*ns+slot)*5+t-1)*4;
                        out[at]=pos==ranked.end()?0:pos-ranked.begin()+1;
                        out[at+1]=covered;
                        out[at+2]=label!=65535;
                        out[at+3]=active;
                        if (out[at] && !covered) throw std::runtime_error("category hit not reachable");
                }
            }
        }
    }
    std::ofstream result(argv[7],std::ios::binary);
    result.write(reinterpret_cast<const char*>(out.data()),out.size());
    std::ofstream stats(std::string(argv[7])+".tsv");
    stats<<ns<<" "<<total_bytes<<" "<<catalog_tags<<" "<<catalog_items<<"\n";
    return result&&stats?0:1;
}
