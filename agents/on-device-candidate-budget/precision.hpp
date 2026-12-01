// Supplementary real wire formats for post-training quantization.
#pragma once
#include <map>
#include <tuple>

struct BitLayout {
    std::string name;
    unsigned bits,dim,percent,quota;
    bool fitted,repeat,open,exclude;
};

inline void store_vector(Bytes &out,const float *x,unsigned n,unsigned bits,bool destination,bool four_levels) {
    if (bits==32) {
        for (unsigned i=0;i<n;++i) append(out,std::bit_cast<uint32_t>(x[i]),4);
        return;
    }
    float scale=0;
    for (unsigned i=0;i<n;++i) scale=bits==1?scale+std::abs(x[i]):std::max(scale,std::abs(x[i]));
    int limit=four_levels?3:(bits==1?1:(1<<(bits-1))-1);
    scale/=bits==1?n:limit;
    // Store a single binary16 destination scale. A positive source scale cancels in ranking.
    if (destination) append(out,std::bit_cast<uint16_t>(static_cast<_Float16>(scale)),2);
    unsigned byte=0,shift=0;
    for (unsigned i=0;i<n;++i) {
        int value=bits==1?(x[i]>=0):(scale?int(std::round(x[i]/scale)):0)+limit;
        if (four_levels) value=scale?std::clamp(int(std::floor((x[i]/scale+4)/2)),0,3):2;
        byte|=unsigned(value)<<shift;
        shift+=bits;
        if (shift==8) {out.push_back(byte);byte=0;shift=0;}
    }
    if (shift) out.push_back(byte);
}

inline void read_vector(Reader &r,float *out,unsigned n,unsigned bits,bool destination,bool four_levels) {
    if (bits==32) {
        for (unsigned i=0;i<n;++i) out[i]=std::bit_cast<float>(r.read(4));
        return;
    }
    float scale=destination?float(std::bit_cast<_Float16>(uint16_t(r.read(2)))):1.f;
    unsigned byte=0,mask=(1u<<bits)-1;
    for (unsigned i=0;i<n;++i) {
        unsigned shift=i*bits%8;
        if (!shift) byte=r.read(1);
        int value=int((byte>>shift)&mask);
        int signed_value=bits==1?(value?1:-1):value-int((1u<<(bits-1))-1);
        out[i]=scale*(four_levels?2*value-3:signed_value);
    }
}

struct BitPacket {
    unsigned bits,dim,quota,featured;
    bool repeat,open,exclude;
    std::vector<Id> items;
    std::unordered_map<Id,unsigned> lookup;
    std::vector<uint8_t> valid;
    FloatFactors decoded;
    explicit BitPacket(const Bytes &wire) {
        Reader r{wire};
        bits=r.read(1);dim=r.read(1);unsigned count=r.read(2);featured=r.read(2);quota=r.read(1);
        unsigned flags=r.read(1);repeat=flags&1;open=flags&2;exclude=flags&4;
        for (unsigned i=0;i<count;++i) {Id id=r.read(4);items.push_back(id);lookup.emplace(id,i);}
        decoded.source.resize(featured*dim);decoded.destination.resize(featured*dim);
        for (unsigned i=0;i<featured;++i) {
            valid.push_back(r.read(1));
            read_vector(r,&decoded.source[i*dim],dim,bits,false,flags&8);
            read_vector(r,&decoded.destination[i*dim],dim,bits,true,flags&8);
        }
        if (r.at!=wire.size()) throw std::runtime_error("invalid packed factors");
    }
    std::pair<std::vector<Id>,bool> rank(const Id *history,unsigned size,
                                         const FloatFactors &table,bool &active) const {
        std::vector<Id> top;
        auto offer=[&](Id id) {
            if (exclude && std::find(history,history+size,id)!=history+size) return;
            if (top.size()<10 && std::find(top.begin(),top.end(),id)==top.end()) top.push_back(id);
        };
        bool tie=false;active=false;
        if (size>1) {
            if (repeat) for (int j=int(size)-1;j>=0;--j) if (open || lookup.contains(history[j])) offer(history[j]);
            auto src=lookup.find(history[size-1]);
            if (src!=lookup.end() && src->second<featured && valid[src->second]) {
                active=true;
                std::vector<std::pair<float,unsigned>> scores;
                const auto *u=&table.source[src->second*dim];
                for (unsigned i=0;i<featured;++i) {
                    float score=0;
                    for (unsigned j=0;j<dim;++j) score+=u[j]*table.destination[i*dim+j];
                    scores.emplace_back(-score,i);
                }
                unsigned q=std::min(featured,quota);
                std::partial_sort(scores.begin(),scores.begin()+std::min(q+1,featured),scores.end());
                if (q && q<featured) tie=scores[q-1].first==scores[q].first;
                for (unsigned i=0;i<q;++i) offer(items[scores[i].second]);
            }
        }
        for (Id id:items) {offer(id);if (top.size()==10) break;}
        return {top,tie};
    }
};

inline int precision_main(int argc,char **argv) {
    if (argc!=7) throw std::runtime_error("usage: --precision SNAPSHOT QUERIES CONFIG OUTPUT SERVER");
    Model m(argv[2],argv[6],false);
    auto left=load<float>(fs::path(argv[2])/"left_f32.bin"),right=load<float>(fs::path(argv[2])/"right_f32.bin");
    auto q=load<uint64_t>(argv[3]);size_t ns=q.size()/15;
    std::ifstream f(argv[4]);std::vector<BitLayout> cs;BitLayout c;
    while (f>>c.name>>c.bits>>c.dim>>c.percent>>c.quota>>c.fitted>>c.repeat>>c.open>>c.exclude) cs.push_back(c);
    if (!f.eof() || cs.empty()) throw std::runtime_error("invalid precision grid");
    std::map<Id,std::vector<size_t>> groups;
    for (size_t i=0;i<ns;++i) groups[q[i*15+3]].push_back(i);
    std::vector<std::vector<uint8_t>> output(cs.size(),std::vector<uint8_t>(ns*5*5));
    std::vector<uint64_t> sent(cs.size()),counts(cs.size()),feature_counts(cs.size());
    for (const auto &[anchor,slots]:groups) {
        auto order=m.server(anchor,512);
        std::map<std::tuple<bool,unsigned,unsigned>,FloatFactors> factors;
        for (size_t ci=0;ci<cs.size();++ci) {
            const auto &cfg=cs[ci];bool four_levels=cfg.bits==22;
            unsigned d=cfg.dim,b=four_levels?2:cfg.bits;
            unsigned per=1+2*((d*b+7)/8)+(b==32?0:2);
            unsigned room=1024-8-20;
            unsigned n=std::min<size_t>(order.size(),std::max(room/(4+per),room*cfg.percent/400));
            unsigned r=std::min(n,(room-4*n)/per);
            n=std::min<size_t>(order.size(),(room-r*per)/4);
            auto [entry,inserted]=factors.try_emplace({cfg.fitted,d,r});
            auto &table=entry->second;
            if (inserted) {
                if (cfg.fitted) {
                    std::unordered_map<Id,unsigned> index;
                    for (unsigned i=0;i<r;++i) index[order[i]]=i;
                    std::vector<Entry> pairs;
                    for (unsigned i=0;i<r;++i) {
                        int k=m.code.at(order[i]);float norm=0;auto start=pairs.size();
                        for (int p=m.direct.ptr[k];p<m.direct.ptr[k+1];++p) {
                            auto dst=index.find(m.raw[m.direct.dest[p]]);
                            if (dst!=index.end()) {
                                float v=std::log1p(m.direct.val[p]);pairs.push_back({i,dst->second,v});norm+=v*v;
                            }
                        }
                        if (norm) for (size_t j=start;j<pairs.size();++j) pairs[j].weight/=std::sqrt(norm);
                    }
                    table=project_factors(pairs,r,d);
                } else for (unsigned i=0;i<r;++i) {
                    size_t at=size_t(m.code.at(order[i]))*m.dim;
                    table.source.insert(table.source.end(),left.begin()+at,left.begin()+at+d);
                    table.destination.insert(table.destination.end(),right.begin()+at,right.begin()+at+d);
                }
            }
            Bytes bytes;
            append(bytes,b,1);append(bytes,d,1);append(bytes,n,2);append(bytes,r,2);append(bytes,cfg.quota,1);
            append(bytes,cfg.repeat|(cfg.open<<1)|(cfg.exclude<<2)|(four_levels<<3),1);
            for (unsigned i=0;i<n;++i) append(bytes,order[i],4);
            for (unsigned i=0;i<r;++i) {
                auto *u=&table.source[i*d];
                bytes.push_back(std::any_of(u,u+d,[](float x){return x!=0;}));
                store_vector(bytes,u,d,b,false,four_levels);
                store_vector(bytes,&table.destination[i*d],d,b,true,four_levels);
            }
            if (bytes.size()+20>1024) throw std::runtime_error("packed factor cap exceeded");
            BitPacket packet(bytes);
            sent[ci]+=slots.size()*bytes.size();counts[ci]+=slots.size()*n;feature_counts[ci]+=slots.size()*r;
            for (auto slot:slots) {
                const auto *rec=&q[slot*15];Id hist[6];std::copy_n(rec+3,6,hist);
                for (unsigned t=1;t<rec[2];++t) {
                    bool active=false;
                    auto [ranked,tie]=packet.rank(hist,t,packet.decoded,active);
                    auto [ref,_]=packet.rank(hist,t,table,active);
                    Id target=hist[t];
                    auto ra=std::find(ranked.begin(),ranked.end(),target),rb=std::find(ref.begin(),ref.end(),target);
                    size_t at=(slot*5+t-1)*5;
                    auto &out=output[ci];
                    out[at]=ra==ranked.end()?0:ra-ranked.begin()+1;
                    out[at+1]=rb==ref.end()?0:rb-ref.begin()+1;
                    out[at+2]=active;out[at+3]=tie;
                    bool seen=std::find(hist,hist+t,target)!=hist+t;
                    out[at+4]=(packet.lookup.contains(target)||(cfg.open&&seen))&&!(cfg.exclude&&seen);
                    if ((out[at]||out[at+1])&&!out[at+4]) throw std::runtime_error("factor hit outside inventory");
                    if (b==32 && out[at]!=out[at+1]) throw std::runtime_error("FP32 did not round trip");
                }
            }
        }
    }
    std::ofstream data(argv[5],std::ios::binary),stats(std::string(argv[5])+".tsv");
    for (size_t i=0;i<cs.size();++i) {
        data.write(reinterpret_cast<const char*>(output[i].data()),output[i].size());
        stats<<cs[i].name<<" "<<ns<<" "<<sent[i]<<" "<<counts[i]<<" "<<feature_counts[i]<<"\n";
    }
    return data&&stats?0:1;
}
