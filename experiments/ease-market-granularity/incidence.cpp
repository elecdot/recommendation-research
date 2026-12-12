// Two-stage scoring via the original bipartite incidence. No item-item table in the runtime.
#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

struct Index {
    int n, m, mode, cap;
    float lambda, norm;
    const int* iptr;
    const uint16_t* users;
    const int* uptr;
    const uint16_t* items;
    const float* left;
    const float* activity;
    const float* right;
    const double* diag;
    const float* prior;
    const int* rptr;
    const uint16_t* rid;
    const float* rval;
};

extern "C" uint64_t incidence(const Index* model, int count, const int* ptr,
                              const uint16_t* ids, int k, uint16_t* top, double* times,
                              float* raw, int64_t* reads) {
    const auto& a=*model;
    const int n=a.n;
    std::vector<float> scores(n),v(a.mode==3?n:0);
    std::vector<double> user(a.m),total(n);
    std::vector<uint16_t> order(n),touched;
    std::vector<uint8_t> marked(a.m);
    touched.reserve(a.m);
    const auto preference=[&](int i,int j){
        return scores[i]==scores[j]?i<j:scores[i]>scores[j];
    };
    auto product=[&](int length,const uint16_t* pivots,const float* weights,
                     bool feedback, int64_t* traffic){
        std::fill(total.begin(),total.end(),0.);
        touched.clear();
        int64_t in=0,out=0;
        for(int r=0;r<length;r++){
            const int i=pivots[r];
            const double q=(weights?double(weights[i]):1.)*a.left[i];
            if(q==0.) continue;
            if(a.diag) total[i]-=a.diag[i]*q;
            in+=a.iptr[i+1]-a.iptr[i];
            for(int b=a.iptr[i];b<a.iptr[i+1];b++){
                const uint16_t u=a.users[b];
                if(!marked[u]){
                    touched.push_back(u);
                    marked[u]=1;
                }
                user[u]+=q;
            }
        }
        for(const uint16_t u:touched){
            const double factor=user[u]*a.activity[u];
            out+=a.uptr[u+1]-a.uptr[u];
            for(int b=a.uptr[u];b<a.uptr[u+1];b++) total[a.items[b]]+=factor;
            marked[u]=0;
            user[u]=0.;
        }
        if(traffic){ traffic[0]=in; traffic[1]=out; }
        for(int j=0;j<n;j++){
            const float y=float(total[j]*a.right[j]/a.norm);
            if(feedback) scores[j]+=a.lambda*y;
            else scores[j]=y;
        }
    };
    using Clock=std::chrono::steady_clock;
    for(int u=0;u<count;u++){
        auto begin=Clock::now();
        int64_t* traffic=reads?reads+int64_t(u)*6:nullptr;
        const int lo=ptr[u],hi=ptr[u+1];
        double mass=0.;
        if(a.mode==3){
            std::fill(v.begin(),v.end(),0.f);
            int edges=0;
            for(int b=lo;b<hi;b++){
                const int i=ids[b];
                for(int q=a.rptr[i];q<a.rptr[i+1];q++){
                    v[a.rid[q]]+=a.rval[q];
                    ++edges;
                }
            }
            int kept=0;
            for(int j=0;j<n;j++) if(v[j]>0){
                mass+=v[j];
                v[j]*=a.lambda;
                ++kept;
            }
            for(int b=lo;b<hi;b++) v[ids[b]]+=1.f;
            int nnz=0;
            for(int j=0;j<n;j++) if(v[j]!=0.f) order[nnz++]=j;
            product(nnz,order.data(),v.data(),false,traffic);
            if(traffic){ traffic[4]=kept;traffic[5]=edges; }
        } else {
            product(hi-lo,ids+lo,nullptr,false,traffic);
            if(a.mode){
                int kept=0;
                // Residuals below this floor can only be self-cancellation here.
                // Positive path weights are bounded away from it by the input checks.
                for(int j=0;j<n;++j){
                    if(scores[j]>1.e-12f) order[kept++]=j;
                    else scores[j]=0.f;
                }
                if(a.mode==1 && kept>a.cap){
                    std::nth_element(order.begin(),order.begin()+a.cap,order.begin()+kept,preference);
                    kept=a.cap;
                    std::sort(order.begin(),order.begin()+kept);
                }
                for(int j=0;j<kept;j++) mass+=scores[order[j]];
                if(a.lambda!=0.f) product(kept,order.data(),scores.data(),true,traffic?traffic+2:nullptr);
                if(traffic)traffic[4]=kept;
            }
        }
        if(a.prior) for(int j=0;j<n;j++) scores[j]+=float(mass)*a.prior[j];
        for(int b=lo;b<hi;b++) scores[ids[b]]=-std::numeric_limits<float>::infinity();
        std::iota(order.begin(),order.end(),0);
        std::nth_element(order.begin(),order.begin()+k,order.end(),preference);
        std::sort(order.begin(),order.begin()+k,preference);
        std::copy(order.begin(),order.begin()+k,top+int64_t(u)*k);
        const auto finish=Clock::now();
        times[u]=std::chrono::duration<double,std::micro>(finish-begin).count();
        if(raw)std::copy(scores.begin(),scores.end(),raw+int64_t(u)*n);
    }
    return sizeof(Index)+sizeof(float)*(scores.capacity()+v.capacity())
        +sizeof(double)*(user.capacity()+total.capacity())
        +sizeof(uint16_t)*(order.capacity()+touched.capacity())+marked.capacity();
}
