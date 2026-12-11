// Stable full-catalog top-k over score lines. The interval filter is lossless.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <numeric>
#include <vector>

template<class T, bool limit>
void run(int users, int items, int groups, int rules, int nc, const int* ks,
         const float* p, const float* e, const float* z, const float* res,
         const int8_t* labels, const double* ac, const int* offsets, const double* bs,
         double* finite_or_zero, double* ray) {
    const int k = ks[nc-1];
    std::vector<double> dc(k), ideal(k+1,0);
    for(int t=0;t<k;t++){dc[t]=1/std::log2(t+2.); ideal[t+1]=ideal[t]+dc[t];}
    #pragma omp parallel
    {
        std::vector<int> eligible, pool, top;
        std::vector<T> base(items),lo(items),hi(items),score(items);
        for(auto* v:{&eligible,&pool,&top})v->reserve(items);
        #pragma omp for schedule(static)
        for(int u=0;u<users;u++){
            const auto start=int64_t(u)*items;
            const auto* pp=p+start;const auto* ee=e+start;const auto* zz=z+start;
            const auto* dd=res+start;const auto* y=labels+start;
            eligible.clear(); int relevant=0;
            for(int j=0;j<items;j++){if(y[j]!=-2)eligible.push_back(j);if(y[j]==1)++relevant;}
            for(int g=0;g<groups;g++){
                const T a=ac[2*g],c=ac[2*g+1];
                for(int j:eligible)
                    base[j]=(limit ? a*T(ee[j]) : (T(pp[j])+a*T(ee[j])))+c*T(zz[j]);
                for(int left=offsets[g]; left<offsets[g+1]; left+=5){
                    const int right=std::min(left+5,offsets[g+1]);
                    T low_b=bs[left],high_b=bs[right-1];
                    int m=0;
                    for(int j:eligible){
                        T x=base[j]+low_b*T(dd[j]),v=base[j]+high_b*T(dd[j]);
                        lo[m++]=std::min(x,v);hi[j]=std::max(x,v);
                    }
                    std::nth_element(lo.begin(),lo.begin()+k-1,lo.begin()+m,std::greater<T>());
                    const T threshold=lo[k-1];pool.clear();
                    for(int j:eligible)if(hi[j]>=threshold)pool.push_back(j);
                    for(int r=left;r<right;r++){
                        T b=bs[r]; for(int j:pool)score[j]=base[j]+b*T(dd[j]);
                        for(int secondary=0;secondary<=(limit?1:0);secondary++){
                            auto better=[&](int i,int j){
                                if(score[i]!=score[j])return score[i]>score[j];
                                if(secondary && pp[i]!=pp[j])return pp[i]>pp[j];
                                return i<j;
                            };
                            top=pool;
                            if(int(top.size())>k){std::nth_element(top.begin(),top.begin()+k,top.end(),better);top.resize(k);}
                            std::sort(top.begin(),top.end(),better);
                            auto* out=(secondary?ray:finite_or_zero)+(int64_t(u)*rules+r)*nc;
                            double total=0;int t=0;
                            for(int rank=0;rank<k;rank++){
                                if(y[top[rank]]==1)total+=dc[rank];
                                if(rank+1==ks[t]){
                                    out[t]=relevant?total/ideal[std::min(ks[t],relevant)]:0.;++t;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
}

extern "C" void score_rules(int users,int items,int groups,int rules,int nc,int lim,
    const int* ks,const float* p,const float* e,const float* z,const float* res,
    const int8_t* labels,const double* ac,const int* offsets,const double* bs,
    double* out,double* ray){
    if(lim) run<double,true>(users,items,groups,rules,nc,ks,p,e,z,res,labels,ac,offsets,bs,out,ray);
    else run<float,false>(users,items,groups,rules,nc,ks,p,e,z,res,labels,ac,offsets,bs,out,ray);
}
