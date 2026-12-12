// Full top-K from an optional sparse walk plus one location score.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

struct Prior {
    int n, groups, kind, power, nearest;
    float lambda, penalty, x_factor, z_factor, norm;
    double global, radius;
    const int* wptr;
    const uint16_t* wid;
    const float* wval;
    const uint16_t* label;
    const int* aptr;
    const uint16_t* aid;
    const double* aval;
    const double* source;
    const double* dest;
    const double* weight;
    const double* xyz;
};

extern "C" uint64_t recommend(const Prior* input,int m,const int* ptr,const uint16_t* history,
                               int k,uint16_t* ids,double* times,float* raw) {
    auto& a=*input;
    using Clock=std::chrono::steady_clock;
    std::vector<float> scores(a.n);
    std::vector<double> sums(a.groups),vote(a.kind==1?a.groups:0);
    std::vector<uint16_t> order(a.n);
    auto better=[&](int i,int j){return scores[i]==scores[j]?i<j:scores[i]>scores[j];};
    for(int u=0;u<m;++u) {
        const auto start=Clock::now();
        std::fill(scores.begin(),scores.end(),0.f);
        std::fill(sums.begin(),sums.end(),0.);
        std::fill(vote.begin(),vote.end(),0.);
        int left=ptr[u],right=ptr[u+1];
        double total=0.;
        for(int q=left;q<right;q++){
            const int i=history[q];
            if(a.wptr) for(int z=a.wptr[i];z<a.wptr[i+1];z++) scores[a.wid[z]]+=a.wval[z];
            if(a.global!=0)total+=a.source[i];
            if(a.kind==1)vote[a.label[i]]+=a.source[i];
            if(a.kind==2)sums[a.label[i]]+=1.;
        }
        if(a.kind==1) for(int g=0;g<a.groups;g++) if(vote[g]!=0.)
            for(int t=a.aptr[g];t<a.aptr[g+1];t++) sums[a.aid[t]]+=vote[g]*a.aval[t];
        for(int j=0;j<a.n;j++) {
            float term=0;
            if(a.kind==1)term=float(sums[a.label[j]]*a.dest[j])/a.norm;
            if(a.kind==2)term=float(sums[a.label[j]]*a.weight[j]);
            if(a.kind==3) {
                const double* b=a.xyz+j*3;
                double stat=0;
                for(int q=left;q<right;++q) {
                    const double* c=a.xyz+3*int(history[q]);
                    const double dx=b[0]-c[0],dy=b[1]-c[1],dz=b[2]-c[2];
                    const double chord=std::sqrt(dx*dx+dy*dy+dz*dz);
                    double x=1./(1.+2.*6371.0088*std::asin(std::min(1.,.5*chord))/a.radius);
                    if(a.power==2)x*=x;
                    stat=a.nearest?std::max(stat,x):stat+x;
                }
                term=float(stat*a.weight[j]);
            }
            const float reference=a.global==0?0.f:float(total*a.global*a.dest[j])/a.norm;
            scores[j]+=a.lambda*(a.x_factor*term);
            scores[j]-=a.penalty*(a.z_factor*reference);
        }
        for(int q=left;q<right;q++)scores[history[q]]=-std::numeric_limits<float>::infinity();
        std::iota(order.begin(),order.end(),0);
        std::nth_element(order.begin(),order.begin()+k,order.end(),better);
        std::sort(order.begin(),order.begin()+k,better);
        std::copy(order.begin(),order.begin()+k,ids+int64_t(u)*k);
        auto finish=Clock::now();
        times[u]=std::chrono::duration<double,std::micro>(finish-start).count();
        if(raw) std::copy(scores.begin(),scores.end(),raw+int64_t(u)*a.n);
    }
    return sizeof(Prior)+sizeof(double)*(sums.capacity()+vote.capacity())
          +sizeof(float)*scores.capacity()+sizeof(uint16_t)*order.capacity();
}
