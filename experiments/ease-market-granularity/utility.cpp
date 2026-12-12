// Hold the discounted group sequence fixed, then change which items occupy it.
// Inputs are immutable full-catalog scores and sorted eligible top-k IDs.
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdint>

extern "C" void cross_slots(int arms,int users,int items,int k,int ng,int ncomparisons,
    const int* pair,const int* group,const int* ptr,const int* columns,
    const int8_t* truth,const float* scores,const uint16_t* top,
    double* cross,double* wins,int* matched) {
    std::vector<double> discounts(k),ideal(k+1);
    for(int a=0;a<k;++a){
        discounts[a]=1/std::log2(a+2.);
        ideal[a+1]=ideal[a]+discounts[a];
    }
    #pragma omp parallel
    {
        std::vector<int> needed(ng),picked(ng),active,positive;
        std::vector<std::vector<int>> relevant(ng);
        #pragma omp for schedule(static)
        for(int u=0;u<users;++u) {
            const auto* labels=truth+int64_t(u)*items;
            positive.clear();
            for(int j=0;j<items;j++)if(labels[j]==1)positive.push_back(j);
            const auto normalizer=ideal[std::min(k,int(positive.size()))];
            for(int j:positive) {
                const int g=group[j];
                int count=0;
                for(int q=ptr[g];q<ptr[g+1];q++) count+=labels[columns[q]]==0;
                if(!count)continue;
                ++matched[u*2];
                if(count>=8)++matched[u*2+1];
                for(int m=0;m<arms;++m){
                    const auto* row=scores+(int64_t(m)*users+u)*items;
                    int twice=0;
                    for(int q=ptr[g];q<ptr[g+1];q++){
                        const int id=columns[q];
                        if(labels[id]!=0)continue;
                        twice+=2*(row[j]>row[id])+(row[j]==row[id]);
                    }
                    double prob=.5*twice/count;
                    wins[(u*arms+m)*2]+=prob;
                    if(count>=8) wins[(u*arms+m)*2+1]+=prob;
                }
            }
            for(int a=0;a<ncomparisons;++a) {
                const int slots=pair[a*2];
                const int sorting=pair[a*2+1];
                const uint16_t* ids=top+(int64_t(slots)*users+u)*k;
                const float* row=scores+(int64_t(sorting)*users+u)*items;
                active.clear();
                for(int q=0;q<k;++q) {
                    int g=group[ids[q]];
                    if(needed[g]++==0) active.push_back(g);
                }
                for(int g:active) {
                    auto& members=relevant[g];
                    members.clear();
                    picked[g]=0;
                    for(int t=ptr[g];t<ptr[g+1];++t) if(labels[columns[t]]!=-2)
                        members.push_back(columns[t]);
                    std::partial_sort(members.begin(),members.begin()+needed[g],members.end(),
                          [&](int i,int j){return row[i]==row[j]?i<j:row[i]>row[j];});
                    needed[g]=0;
                }
                double dcg=0;
                for(int q=0;q<k;++q){
                    const int g=group[ids[q]];
                    const int id=relevant[g][picked[g]++];
                    dcg+=discounts[q]*(labels[id]==1);
                }
                cross[u*ncomparisons+a]=dcg/normalizer;
            }
        }
    }
}
