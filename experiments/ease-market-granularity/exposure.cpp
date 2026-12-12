// Expected discounted gain within a fixed ranking, before normalization by actual IDCG.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <vector>

namespace {
constexpr int groups = 6;
constexpr int fields = 11;
using Profile = std::array<double,fields>;
// raw, six projections, exact residual for mapped and for groups >=8,
// exact contribution in singletons, residual in octave groups >=8.
}

extern "C" void gains(int users,int items,int size,int k,const int* codes,
                      const int* all,const int8_t* located,
                      const int8_t* y,const float* scores,double* result) {
    std::vector<double> discount(k+1);
    for(int l=0;l<k;++l) discount[l+1]=discount[l]+1./std::log2(2.+l);
    #pragma omp parallel
    {
        std::vector<int> denom(size),numer(size),order(items);
        #pragma omp for schedule(static)
        for(int u=0;u<users;++u) {
            const int8_t* labels=y+int64_t(u)*items;
            const float* score=scores+int64_t(u)*items;
            std::copy(all,all+size,denom.begin());
            std::fill(numer.begin(),numer.end(),0);
            int eligible=0,positive=0;
            for(int i=0;i<items;++i){
                if(labels[i]!=-2) order[eligible++]=i;
                if(labels[i]==0) continue;
                const int* ids=codes+int64_t(i)*groups;
                if(labels[i]==1){
                    ++positive;
                    for(int g=0;g<groups;++g) ++numer[ids[g]];
                } else {
                    for(int g=0;g<groups;++g) --denom[ids[g]];
                }
            }
            auto earlier=[&](int i,int j){return score[i]==score[j]?i<j:score[i]>score[j];};
            if(eligible>k)
                std::nth_element(order.begin(),order.begin()+k,order.begin()+eligible,earlier);
            std::sort(order.begin(),order.begin()+k,earlier);
            auto project=[&](int i) {
                const int* ids=codes+int64_t(i)*groups;
                Profile v;
                v[0]=labels[i];
                for(int g=0;g<groups;++g) v[1+g]=double(numer[ids[g]])/denom[ids[g]];
                const double within=labels[i]-v[4];
                v[7]=located[i]?within:0.;
                v[8]=denom[ids[3]]>=8?within:0.;
                v[9]=denom[ids[3]]==1?labels[i]:0.;
                v[10]=denom[ids[5]]>=8?labels[i]-v[6]:0.;
                return v;
            };
            Profile stable{},fair{};
            for(int a=0,b;a<k;a=b){
                b=a;
                Profile mass{};
                const float value=score[order[a]];
                for(;b<k && score[order[b]]==value;++b){
                    auto p=project(order[b]);
                    for(int f=0;f<fields;++f){
                        stable[f]+=(discount[b+1]-discount[b])*p[f];
                        mass[f]+=p[f];
                    }
                }
                int count=b-a;
                if(b==k && k<eligible && score[order[k]]==value){
                    for(int l=k;l<eligible;++l) if(score[order[l]]==value){
                        ++count;
                        auto p=project(order[l]);
                        for(int f=0;f<fields;++f) mass[f]+=p[f];
                    }
                }
                for(int f=0;f<fields;++f)
                    fair[f]+=(discount[b]-discount[a])*mass[f]/count;
            }
            double norm=discount[std::min(k,positive)];
            for(int f=0;f<fields;++f){
                result[(u*2)*fields+f]=stable[f]/norm;
                result[(u*2+1)*fields+f]=fair[f]/norm;
            }
        }
    }
}
